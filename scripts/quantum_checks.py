"""Recalculate the two statevector checks used in Figure 5."""
from __future__ import annotations

import argparse
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd
import qiskit
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector


ROOT = Path(__file__).resolve().parents[1]
SHOTS = 4096
SEED = 20261121


def check_interactions(assembly: pd.DataFrame) -> pd.DataFrame:
    """Recover the difference of compartment gaps from a signed amplitude."""
    wild_type = assembly.query("phase == 'Confirm' and variant == 'WT'")
    conditions = [
        ("Low", "Cytosol"), ("Low", "Periplasm"),
        ("Higher", "Cytosol"), ("Higher", "Periplasm"),
    ]
    transform = QuantumCircuit(2)
    transform.h([0, 1])
    rows = []
    for block, frame in wild_type.groupby("block"):
        fractions = frame.set_index(["phosphate_group", "compartment"]).dimer_fraction
        values = fractions.loc[conditions].to_numpy(dtype=float)
        centered = values - np.mean(values)
        norm = np.linalg.norm(centered)
        if norm:
            amplitudes = Statevector(centered / norm).evolve(transform).data
            circuit_pp = -200 * norm * amplitudes[3].real
        else:
            # A constant vector has zero interaction and no normalized encoding.
            circuit_pp = 0.0
        direct_pp = 100 * ((values[1] - values[0]) - (values[3] - values[2]))
        np.testing.assert_allclose(circuit_pp, direct_pp, atol=1e-12, rtol=0)
        rows.append({"block": block, "direct_pp": direct_pp, "qiskit_pp": circuit_pp,
                     "absolute_difference_pp": abs(circuit_pp - direct_pp)})
    if len(rows) != 6:
        raise ValueError("Expected the six confirmatory WT blocks.")
    return pd.DataFrame(rows)


def extreme_assignments(contrasts: np.ndarray) -> list[int]:
    """Enumerate assignments at least as extreme as the observed absolute mean."""
    threshold = abs(contrasts.mean())
    marked = []
    for assignment in range(2 ** len(contrasts)):
        signs = np.array([1 - 2 * ((assignment >> k) & 1) for k in range(len(contrasts))])
        statistic = abs((signs * contrasts).mean())
        if statistic >= threshold or np.isclose(statistic, threshold, rtol=1e-12, atol=1e-12):
            marked.append(assignment)
    return marked


def flip_selected_bits(circuit: QuantumCircuit, assignment: int, n: int) -> None:
    """Map a selected basis string to the all-ones control pattern, or undo it."""
    for bit in range(n):
        if not ((assignment >> bit) & 1):
            circuit.x(bit)


def phase_flip_all_ones(circuit: QuantumCircuit, n: int) -> None:
    circuit.h(n - 1)
    circuit.mcx(list(range(n - 1)), n - 1)
    circuit.h(n - 1)


def sign_flag_state(n: int, marked: list[int], iterations: int) -> Statevector:
    """Amplify designated sign strings, then write membership to a separate flag."""
    circuit = QuantumCircuit(n + 1)
    signs = list(range(n))
    circuit.h(signs)
    for _ in range(iterations):
        for pattern in marked:
            flip_selected_bits(circuit, pattern, n)
            phase_flip_all_ones(circuit, n)
            flip_selected_bits(circuit, pattern, n)
        # This diffuser differs from the conventional one by a global phase.
        circuit.h(signs)
        circuit.x(signs)
        phase_flip_all_ones(circuit, n)
        circuit.x(signs)
        circuit.h(signs)
    for pattern in marked:
        flip_selected_bits(circuit, pattern, n)
        circuit.mcx(signs, n)
        flip_selected_bits(circuit, pattern, n)
    return Statevector.from_instruction(circuit)


def wilson_interval(successes: int, n: int) -> tuple[float, float]:
    p = successes / n
    z = NormalDist().inv_cdf(0.975)
    denominator = 1 + z**2 / n
    center = (p + z**2 / (2 * n)) / denominator
    radius = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denominator
    return center - radius, center + radius


def check_sign_flips(blocks: pd.DataFrame) -> pd.DataFrame:
    selected = blocks.loc[blocks.phase == "Confirm"].sort_values("block")
    n = len(selected)
    extreme_wt = extreme_assignments(selected.wt_low.to_numpy())
    extreme_cell = extreme_assignments(selected.cell.to_numpy())
    if extreme_wt != extreme_cell:
        raise ValueError("The two endpoints have different marked sign assignments.")
    p = len(extreme_wt) / (2**n)
    rows = []
    for iterations in range(4):
        state = sign_flag_state(n, extreme_wt, iterations)
        flag_probability = state.probabilities(qargs=[n])[1]
        analytic = np.sin((2 * iterations + 1) * np.arcsin(np.sqrt(p))) ** 2
        np.testing.assert_allclose(flag_probability, analytic, atol=2e-12, rtol=0)
        seed = SEED + iterations
        state.seed(seed)
        count = state.sample_counts(SHOTS, qargs=[n]).get("1", 0)
        lo, hi = wilson_interval(count, SHOTS)
        rows.append({
            "iterations": iterations, "extreme_assignments": len(extreme_wt),
            "total_assignments": 2**n, "sign_flip_p": p,
            "marked_integers": ",".join(str(x) for x in extreme_wt),
            "qiskit_flag_probability": flag_probability, "analytic_probability": analytic,
            "seed": seed, "shots": SHOTS, "flag_counts": count, "frequency": count / SHOTS,
            "wilson_low": lo, "wilson_high": hi, "qiskit_version": qiskit.__version__,
        })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    assembly = pd.read_csv(args.results / "assembly.csv", converters={"dimer_fraction": float})
    assembly = assembly.loc[assembly.within_target & (assembly.eligibility == "Qualified")]
    blocks = pd.read_csv(args.results / "blocks.csv")
    interactions = check_interactions(assembly)
    comparisons = interactions.merge(blocks.loc[blocks.phase == "Confirm"], on="block",
                                     how="left", validate="one_to_one")
    np.testing.assert_allclose(comparisons.direct_pp, comparisons.wt_interaction, atol=1e-10)
    interactions.to_csv(args.results / "quantum_interactions.csv", index=False)
    check_sign_flips(blocks).to_csv(args.results / "quantum_sign_flips.csv", index=False)
    print(f"Qiskit {qiskit.__version__}. Maximum interaction discrepancy "
          f"{interactions.absolute_difference_pp.max():.3g} percentage points.")


if __name__ == "__main__":
    main()

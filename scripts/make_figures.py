"""Create the five manuscript figures from the analysis and circuit-check CSVs."""
from __future__ import annotations

import argparse
from io import BytesIO
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import t


ROOT = Path(__file__).resolve().parents[1]
WIDTH = 180 / 25.4
DPI = 600
INK = "#182C37"
BLUE = "#1A6578"
RUST = "#AC5133"
SLATE = "#73818B"
GRID = "#DBE2E5"
TEAL_LIGHT = "#80AAB1"
RUST_LIGHT = "#CE9F8D"

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.2, "axes.titlesize": 9.5,
    "axes.titleweight": "bold", "axes.labelsize": 8.2, "axes.linewidth": 0.65,
    "axes.edgecolor": SLATE, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 7.8, "ytick.labelsize": 7.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "legend.frameon": False, "legend.fontsize": 7.7,
    "pdf.fonttype": 42, "pdf.use14corefonts": False, "savefig.facecolor": "white",
    "figure.facecolor": "white", "axes.unicode_minus": True,
})


def title(ax, letter: str, text: str) -> None:
    ax.set_title(f"{letter}   {text}", loc="left", pad=10)


def grid(ax, direction="y") -> None:
    ax.set_axisbelow(True)
    ax.grid(axis=direction, linewidth=0.55, color=GRID)


def mean_ci(values) -> tuple[float, float]:
    """Pointwise two-sided 95% Student t interval, expressed as center and radius."""
    v = np.asarray(values, dtype=float)
    return v.mean(), t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))


def spread(n: int, width: float) -> np.ndarray:
    return np.linspace(-width, width, n)


def key(marker, color, label, filled=False):
    return Line2D([], [], linestyle="none", marker=marker, markersize=4.5,
                  markerfacecolor=color if filled else "white", markeredgecolor=color,
                  markeredgewidth=0.9, label=label)


def export(fig, folder: Path, number: int) -> None:
    base = folder / f"Figure_{number}"
    fig.savefig(base.with_suffix(".pdf"), format="pdf",
                metadata={"Creator": "Matplotlib", "CreationDate": None})
    # Set 600-dpi physical dimensions explicitly and remove the alpha channel.
    with BytesIO() as buf:
        fig.savefig(buf, format="png", dpi=DPI)
        buf.seek(0)
        with Image.open(buf) as im:
            im.convert("RGB").save(base.with_suffix(".tif"), format="TIFF",
                                   dpi=(DPI, DPI), compression="tiff_lzw")
    plt.close(fig)


def assembly_conditions(assembly):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.15), sharey=True)
    fig.subplots_adjust(left=.101, right=.985, top=.83, bottom=.255, wspace=.12)
    for ax, variant, label, color, muted in zip(
        axes, ["WT", "Q88N/R100K"], ["A", "B"], [BLUE, RUST], [TEAL_LIGHT, RUST_LIGHT]
    ):
        data = assembly.loc[assembly.variant == variant]
        title(ax, label, "Wild type" if variant == "WT" else variant)
        grid(ax)
        for index, phosphate in enumerate(["Low", "Higher"]):
            subset = data.loc[data.phosphate_group == phosphate]
            matrix = subset.pivot(index="block", columns="compartment",
                                  values="dimer_fraction")[["Cytosol", "Periplasm"]] * 100
            x = np.array([0, 1]) + 2.35 * index
            for offset, (_, row) in zip(spread(len(matrix), .13), matrix.iterrows()):
                ax.plot(x + offset, row, color=muted, lw=.83, zorder=2)
                ax.scatter(x + offset, row, s=12, facecolors="white", edgecolors=color,
                           linewidths=.68, zorder=3)
            for xx, value in zip(x, matrix.mean()):
                ax.plot([xx-.16, xx+.16], [value, value], color=INK, lw=1.6, zorder=4)
            ax.text(x.mean(), -.245, f"{phosphate} phosphate", transform=ax.get_xaxis_transform(),
                    ha="center", fontsize=7.8)
        ax.axvline(1.675, linestyle=":", color=GRID, lw=.8)
        ax.set(xlim=(-.38, 3.73), ylim=(0, 80), yticks=np.arange(0, 81, 20))
        ax.set_xticks([0, 1, 2.35, 3.35], ["Cytosol", "Periplasm"] * 2, fontsize=7.2)
    axes[0].set_ylabel("Dimer-associated band signal (%)")
    return fig


def phosphate_interactions(assembly, blocks):
    fig = plt.figure(figsize=(WIDTH, 3.45))
    gs = fig.add_gridspec(1, 3, width_ratios=[2.22, 1, 1], left=.091, right=.976,
                          top=.78, bottom=.24, wspace=.36)
    ax, low, high = [fig.add_subplot(gs[0, i]) for i in range(3)]
    title(ax, "A", "Compartment × phosphate")
    blocks = blocks.sort_values("block")
    y = np.arange(len(blocks))
    ax.hlines(y, blocks.double_interaction, blocks.wt_interaction,
              linewidth=.85, color="#AAB7BC")
    for col, marker, color in [("wt_interaction", "o", BLUE), ("double_interaction", "s", RUST)]:
        ax.scatter(blocks[col], y, s=21, marker=marker, color=color, zorder=4)
        mean, half = mean_ci(blocks[col])
        ax.errorbar(mean, 6.35, xerr=half, fmt=marker, ms=4.4, color=color,
                    capsize=2.6, capthick=.9, lw=1.3, zorder=4)
    ax.axhline(5.68, lw=.65, color=GRID)
    ax.set_yticks([*y, 6.35], [*blocks.block, "Mean"])
    ax.set(xlim=(0, 27), xticks=[0, 5, 10, 15, 20, 25], ylim=(6.9, -.64),
           xlabel="Low minus higher compartment gap (pp)")
    grid(ax, "x")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.legend(handles=[key("o", BLUE, "WT", True), key("s", RUST, "Q88N/R100K", True)],
               loc="lower left", bbox_to_anchor=(.08, .012), ncol=2, handletextpad=.25,
               columnspacing=1.2)
    # Separate linear axes preserve the within-condition spread in measured exposure.
    fig.text(low.get_position().x0, .836, "B   External phosphate", weight="bold", fontsize=9.5)
    styles = [(low, "Low", [.095, .100, .105], (.0937,.1074), "%.3f"),
              (high, "Higher", [4.92, 5.00, 5.08], (4.89,5.105), "%.2f")]
    for phosph_ax, group, ticks, limits, tickformat in styles:
        for pos, block in enumerate(blocks.block):
            subset = assembly[(assembly.phosphate_group == group) & (assembly.block == block)]
            vals = subset.sort_values(["variant", "compartment"]).phosphate_mM
            phosph_ax.scatter(vals, pos+spread(len(vals), .23), s=12, linewidth=.7,
                              facecolor="white", edgecolor=SLATE, zorder=3)
        phosph_ax.set(ylim=ax.get_ylim(), xlim=limits, yticks=y)
        phosph_ax.set_xticks(ticks, [tickformat % v for v in ticks], fontsize=7.1)
        phosph_ax.spines["left"].set_visible(False)
        phosph_ax.tick_params(axis="y", left=False, labelleft=False)
        phosph_ax.text(.5, .988, group, ha="center", va="bottom", fontsize=8.0,
                       transform=phosph_ax.transAxes)
        grid(phosph_ax, "y")
    center = (low.get_position().x0 + high.get_position().x1) / 2
    fig.text(center, .116, "Measured phosphate (mM)", ha="center", fontsize=8.2)
    return fig


def metal_enrichment(metals, blocks):
    fig, (left, right) = plt.subplots(1, 2, figsize=(WIDTH, 3.45), gridspec_kw={"width_ratios":[1.18, 1]})
    fig.subplots_adjust(left=.10, right=.978, top=.79, bottom=.248, wspace=.34)
    title(left, "A", "Metal loading")
    title(right, "B", "Enrichment contrasts")
    grid(left)
    for j, (matrix, variant) in enumerate([
        ("Cell isolate", "WT"), ("Cell isolate", "Q88N/R100K"),
        ("Soluble", "WT"), ("Soluble", "Q88N/R100K"),
    ]):
        subset = metals.loc[(metals.matrix == matrix) & (metals.variant == variant)].sort_values("block")
        for dx, col, marker, color in [
            (-.17, "dy_per_protein", "o", BLUE), (.17, "nd_per_protein", "^", RUST)
        ]:
            vals = subset[col].to_numpy()
            x = j + dx
            left.scatter(x+spread(len(vals), .085), vals, s=14, marker=marker, facecolor="white",
                         edgecolor=color, linewidth=.7, zorder=3)
            mean, half = mean_ci(vals)
            left.errorbar(x, mean, yerr=half, fmt="_", markersize=8, color=INK, lw=1.1,
                          capsize=2.3, capthick=.8, zorder=4)
    left.set(ylabel="Metal per recovered protein (mol/mol)", xlim=(-.5,3.5),
             ylim=(0, 1.9), yticks=[0,.4,.8,1.2,1.6])
    left.set_xticks(range(4), ["WT", "Double"]*2)
    left.axvline(1.5, lw=.75, ls=":", color=GRID)
    for i, group in enumerate(["Cell isolate", "Soluble"]):
        left.text(i*2+.5, -.226, group, transform=left.get_xaxis_transform(), ha="center",
                  fontsize=8)
    fig.legend(handles=[key("o", BLUE, "Dy"), key("^", RUST, "Nd")],
               loc="upper left", bbox_to_anchor=(.092, .995), ncol=2, handletextpad=.24,
               columnspacing=1)
    grid(right)
    right.axhline(0, lw=.82, color=SLATE)
    for idx, col in enumerate(["cell", "soluble", "cell_minus_soluble"]):
        v = blocks.sort_values("block")[col].to_numpy()
        right.scatter(idx + spread(len(v), .112), v, marker="o", s=16, facecolor="white",
                      edgecolor=BLUE, linewidth=.75, zorder=3)
        mean, half = mean_ci(v)
        right.errorbar(idx, mean, yerr=half, fmt="_", ms=9, color=INK, lw=1.2,
                       capsize=3, capthick=.9, zorder=4)
        right.text(idx, max(v.max(), mean+half)+.135, f"{2**mean:.2f}×",
                   ha="center", color=INK, weight="semibold", fontsize=8)
    right.set(xlim=(-.43,2.43), ylim=(-.1,2.43), yticks=[0,.5,1,1.5,2],
              ylabel="Within-block contrast (log₂ units)")
    right.set_xticks(range(3), ["Cell\nisolate", "Soluble", "Cell minus\nsoluble"])
    return fig


def s67t_forecasts(holdout, forecasts):
    fig, (left, right) = plt.subplots(1, 2, figsize=(WIDTH, 3.10), gridspec_kw={"width_ratios":[1.14, 1]})
    fig.subplots_adjust(left=.10, right=.976, top=.785, bottom=.208, wspace=.32)
    title(left, "A", "S67T enrichment by block")
    title(right, "B", "Forecast error")
    holdout = holdout.sort_values("block")
    labels = holdout.block.to_list()
    x = np.arange(len(labels))
    grid(left)
    left.scatter(x, holdout.holdout, s=26, color=INK, zorder=4)
    for model, ls, color in [("Simple", ":", RUST), ("Augmented", "--", BLUE)]:
        pred = forecasts.loc[model]
        left.axhline(pred, lw=1.35, linestyle=ls, color=color,
                     label=f"{model}  {pred:+.2f}")
    left.legend(loc="lower left", bbox_to_anchor=(-.026,1.185), ncol=2,
                columnspacing=1.15, handlelength=1.75, borderaxespad=0)
    left.set(ylim=(.45,1.36), yticks=[.5,.7,.9,1.1,1.3], xlim=(-.38,len(x)-.62),
             xlabel="Holdout block", ylabel="S67T/WT enrichment (log₂ ratio)")
    left.set_xticks(x, labels)
    grid(right)
    data = holdout[["simple_error", "augmented_error"]].to_numpy()
    for offset, vals in zip(spread(len(data), .052), data):
        xx = np.array([0, 1])+offset
        right.plot(xx, vals, lw=.83, color="#A8B6BA")
        right.scatter(xx, vals, s=18, facecolor="white", edgecolor=SLATE, linewidth=.8, zorder=3)
    means = data.mean(axis=0)
    right.scatter([0,1], means, color=INK, marker="D", s=25, zorder=4)
    for idx, val in enumerate(means):
        right.text(idx, data[:, idx].max() + .035, f"{val:.3f}", ha="center",
                   fontsize=8, weight="semibold")
    right.set(ylim=(-.038,.81), yticks=[0,.2,.4,.6,.8], xlim=(-.26,1.26),
              ylabel="Absolute error (log₂ units)")
    right.set_xticks([0,1], ["Simple", "Augmented"])
    return fig


def circuit_verification(interactions, flips):
    fig, (left, right) = plt.subplots(1, 2, figsize=(WIDTH, 3.28))
    fig.subplots_adjust(left=.10, right=.976, top=.79, bottom=.215, wspace=.33)
    title(left, "A", "WT interaction")
    title(right, "B", "Sign-flip amplification")
    grid(left)
    data = interactions.sort_values("block")
    x = np.arange(len(data))
    left.scatter(x, data.direct_pp, marker="o", s=50, facecolor="white",
                 edgecolor=BLUE, lw=1.05, label="Arithmetic")
    left.scatter(x, data.qiskit_pp, marker="o", s=9, facecolor=RUST,
                 edgecolor="none", zorder=4, label="Qiskit")
    left.legend(loc="lower left", bbox_to_anchor=(-.026,1.19), ncol=2, columnspacing=1.0,
                handletextpad=.15, borderaxespad=0)
    left.set(xlim=(-.45,5.45), xlabel="Confirmatory block",
             ylabel="Compartment × phosphate (pp)", ylim=(19.8,24.05), yticks=np.arange(20,25))
    left.set_xticks(x, data.block)
    grid(right)
    f = flips.sort_values("iterations")
    right.plot(f.iterations, f.qiskit_flag_probability, color=BLUE, lw=1.3, marker="o",
               mfc="white", ms=4.7, label="Statevector")
    yerr = np.vstack([f.frequency-f.wilson_low, f.wilson_high-f.frequency])
    right.errorbar(f.iterations+.065, f.frequency, yerr=yerr, fmt="s", color=RUST,
                   capsize=2, capthick=.85, ms=3.3, lw=.85, label="4,096 shots")
    right.legend(loc="lower left", bbox_to_anchor=(-.03,1.19), ncol=2, columnspacing=1.15,
                 handletextpad=.32, borderaxespad=0)
    right.set(xlim=(-.2,3.25), xticks=range(4), ylim=(-.03,1.03), yticks=[0,.25,.5,.75,1],
              ylabel="Flag probability", xlabel="Grover iterations")
    right.annotate("2 of 64 sign patterns", (0, f.qiskit_flag_probability.iloc[0]),
                   xytext=(18, -4), textcoords="offset points", fontsize=7.4)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--output", type=Path, default=ROOT / "figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    def read(name):
        return pd.read_csv(args.results / f"{name}.csv")

    assembly = read("assembly")
    metals = read("metals")
    blocks = read("blocks")
    confirmation = blocks.loc[blocks.phase == "Confirm"]
    asm = assembly.loc[(assembly.phase == "Confirm") & assembly.within_target
                       & (assembly.eligibility == "Qualified")]
    metal = metals.loc[(metals.phase == "Confirm") & metals.within_target
                       & (metals.eligibility == "Qualified")]
    holdout = blocks.loc[blocks.phase == "Holdout"]
    forecasts = read("forecasts").set_index("model").prediction
    figures = [
        assembly_conditions(asm), phosphate_interactions(asm, confirmation),
        metal_enrichment(metal, confirmation), s67t_forecasts(holdout, forecasts),
        circuit_verification(read("quantum_interactions"), read("quantum_sign_flips")),
    ]
    for num, fig in enumerate(figures, start=1):
        export(fig, args.output, num)


if __name__ == "__main__":
    main()

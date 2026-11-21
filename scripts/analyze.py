"""Recompute Hans-lanmodulin paired effects from condition-level workbook entries.

Run from any directory: python scripts/analyze.py
The exported contrasts use eligible records in matched blocks. Workbook formula
caches and the separate manuscript tables are used only for reconciliation.
"""

import argparse
import hashlib
import itertools
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import t


ROOT = Path(__file__).resolve().parents[1]
SOURCE = 'R15_Lanmodulin_Validated_Results.xlsx'
TABLES = 'Frontiers_Lanmodulin_Tables.xlsx'
PHASES = ('Pilot', 'Confirm', 'Holdout')
ASM_FIELDS = ('block', 'phase', 'variant', 'compartment', 'phosphate_group', 'phosphate_mM',
              'dimer_AU', 'monomer_AU', 'localization_qc', 'crosslink_qc', 'signal_qc',
              'exposure_qc', 'source_id')
MET_FIELDS = ('block', 'phase', 'variant', 'matrix', 'phosphate_mM',
              'protein_dy_nM', 'protein_nd_nM', 'pool_dy_nM', 'pool_nd_nM',
              'protein_dy_loq_nM', 'protein_nd_loq_nM', 'pool_dy_loq_nM', 'pool_nd_loq_nM',
              'recovery_qc', 'handling_qc', 'blanks_qc', 'exposure_qc', 'source_id')
METAL_PAIRS = tuple(zip(MET_FIELDS[5:9], MET_FIELDS[9:13]))
BLOCK_KEYS = ('wt_low', 'wt_higher', 'wt_interaction', 'double_low', 'double_higher',
              'double_interaction', 'cell', 'soluble', 'cell_minus_soluble', 'holdout',
              'simple_error', 'augmented_error', 'error_difference',
              'simple_correct', 'augmented_correct')
LOG_RATIOS = {'cell', 'soluble', 'cell_minus_soluble', 'holdout'}
SIGN_SCORES = {'simple_correct', 'augmented_correct'}
ERRORS = {'simple_error', 'augmented_error', 'error_difference'}
PRIMARY = ('wt_low', 'cell')


def eligibility(row, fields, qc_fields, is_assembly):
    """Reapply the workbook's input and QC rules before deriving any ratios."""
    flags = [row[k] for k in qc_fields]
    if 'FAIL' in flags:
        return 'Failed QC'
    if not row['source_id'] or any(v in (None, '') for v in flags):
        return 'Incomplete'
    if not all(isinstance(row[k], (int, float)) and math.isfinite(row[k]) for k in fields):
        return 'Incomplete'
    if flags != ['PASS'] * 4:
        return 'Invalid controls'
    if is_assembly:
        valid = min(row[k] for k in fields) >= 0 and row['dimer_AU'] + row['monomer_AU'] > 0
    else:
        valid = row['phosphate_mM'] >= 0 and all(
            row[value] > row[limit] > 0 for value, limit in METAL_PAIRS)
    return 'Qualified' if valid else 'Below LOQ / invalid'


def assay_rows(sheet, targets, is_assembly):
    fields = ASM_FIELDS if is_assembly else MET_FIELDS
    start, stop = (5, 8) if is_assembly else (4, 13)
    qc_fields = fields[stop:-1]
    records = []
    empty = Counter()
    for number, values in enumerate(sheet.iter_rows(min_row=8, values_only=True), 8):
        row = dict(zip(fields, values))
        if not any(v is not None for v in values[start:len(fields)]) and (
                is_assembly or values[22] is None):
            empty[row['phase']] += 1
            continue
        row['source_row'] = number
        row['within_target'] = int(row['block'][1:]) <= targets[row['phase']]
        row['eligibility'] = eligibility(row, fields[start:stop], qc_fields, is_assembly)
        qualified = row['eligibility'] == 'Qualified'
        if is_assembly:
            row['dimer_fraction'] = (row['dimer_AU'] / (row['dimer_AU'] + row['monomer_AU'])
                                     if qualified else None)
        else:
            row['recovered_protein_nM'] = values[22]
            for name in ('bound_dy_nd', 'pool_dy_nd', 'enrichment', 'dy_per_protein', 'nd_per_protein'):
                row[name] = None
            if qualified:
                row['bound_dy_nd'] = row['protein_dy_nM'] / row['protein_nd_nM']
                row['pool_dy_nd'] = row['pool_dy_nM'] / row['pool_nd_nM']
                row['enrichment'] = row['bound_dy_nd'] / row['pool_dy_nd']
                if isinstance(values[22], (int, float)) and values[22] > 0:
                    row['dy_per_protein'] = row['protein_dy_nM'] / values[22]
                    row['nd_per_protein'] = row['protein_nd_nM'] / values[22]
        records.append(row)
    data = pd.DataFrame(records)
    condition = ['block', 'phase', 'variant'] + (['compartment', 'phosphate_group']
                                                 if is_assembly else ['matrix'])
    if data.duplicated(condition).any():
        raise ValueError(f'Duplicate block-condition keys in {sheet.title}.')
    return data, empty


def target_records(df):
    return df.loc[df['within_target'] & df.eligibility.eq('Qualified')]


def compute_blocks(assembly, metals, predictions):
    band = target_records(assembly).set_index(
        ['phase', 'block', 'variant', 'compartment', 'phosphate_group']).dimer_fraction
    enrichment = target_records(metals).set_index(['phase', 'block', 'variant', 'matrix']).enrichment
    keys = pd.concat([df.loc[df.within_target, ['phase', 'block']] for df in (assembly, metals)])
    records = []
    for phase, block in keys.drop_duplicates().itertuples(index=False, name=None):
        row = {'phase': phase, 'block': block}
        if phase in ('Confirm', 'Pilot'):
            for name, variant in [('wt', 'WT'), ('double', 'Q88N/R100K')]:
                for group in ('Low', 'Higher'):
                    pair = [band.get((phase, block, variant, c, group), np.nan)
                            for c in ('Periplasm', 'Cytosol')]
                    row[f'{name}_{group.lower()}'] = 100 * (pair[0] - pair[1])
                row[f'{name}_interaction'] = row[f'{name}_low'] - row[f'{name}_higher']
            for name, matrix in [('cell', 'Cell isolate'), ('soluble', 'Soluble')]:
                row[name] = math.log2(enrichment.get((phase, block, 'Q88N/R100K', matrix), np.nan)
                                      / enrichment.get((phase, block, 'WT', matrix), np.nan))
            row['cell_minus_soluble'] = row['cell'] - row['soluble']
        elif phase == 'Holdout':
            row['holdout'] = math.log2(enrichment.get((phase, block, 'S67T', 'Cell isolate'), np.nan)
                                       / enrichment.get((phase, block, 'WT', 'Cell isolate'), np.nan))
            for model, prediction in predictions.items():
                key = model.lower()
                row[f'{key}_error'] = abs(row['holdout'] - prediction)
                row[f'{key}_correct'] = (float(np.sign(prediction) == np.sign(row['holdout']))
                                         if pd.notna(row['holdout']) else np.nan)
            row['error_difference'] = row['simple_error'] - row['augmented_error']
        else:
            raise ValueError(f'Unknown phase {phase!r}.')
        records.append(row)
    return pd.DataFrame(records).reindex(columns=['phase', 'block', *BLOCK_KEYS])


def summary(values, interval=True):
    data = np.asarray(values.dropna(), dtype=float)
    n = len(data)
    mean = float(np.mean(data)) if n else np.nan
    sd = float(np.std(data, ddof=1)) if n > 1 else np.nan
    margin = t.ppf(.975, n - 1) * sd / math.sqrt(n) if n > 1 and interval else np.nan
    return dict(n=n, mean=mean, sd=sd, ci_low=mean - margin, ci_high=mean + margin)


def effects_summary(blocks):
    records = []
    for phase, group in blocks.groupby('phase', sort=False):
        keys = BLOCK_KEYS[9:] if phase == 'Holdout' else BLOCK_KEYS[:9]
        for key in keys:
            result = summary(group[key], key not in SIGN_SCORES)
            unit = ('log2 ratio' if key in LOG_RATIOS else 'proportion' if key in SIGN_SCORES
                    else 'log2 error' if key in ERRORS else 'pp')
            if key in LOG_RATIOS:
                for field, target in [('mean', 'fold'), ('ci_low', 'fold_low'), ('ci_high', 'fold_high')]:
                    result[target] = 2 ** result[field]
            records.append(dict(phase=phase, contrast=key, unit=unit, **result))
    return pd.DataFrame(records)


def sensitivity(blocks):
    """Exact sign-flips of the paired mean and deletion of one matched block."""
    loo, tests = [], []
    confirm = blocks[blocks.phase == 'Confirm'].set_index('block')
    for key in PRIMARY:
        values = confirm[key].dropna()
        for block in values.index:
            estimate = values.drop(block).mean()
            loo.append(dict(contrast=key, omitted_block=block, n=len(values)-1, mean=estimate,
                            fold=2 ** estimate if key == 'cell' else None))
        observed = abs(values.mean())
        patterns = itertools.product([-1, 1], repeat=len(values))
        extreme = sum(abs(np.mean(values.to_numpy() * signs)) >= observed - 1e-12 for signs in patterns)
        n = len(values)
        deletions = [r['mean'] for r in loo if r['contrast'] == key]
        tests.append(dict(contrast=key, n=n, positive=int((values > 0).sum()), extreme=extreme,
                          assignments=2 ** n, p_exact=extreme / 2 ** n,
                          loo_min=min(deletions), loo_max=max(deletions),
                          loo_fold_min=2 ** min(deletions) if key == 'cell' else None,
                          loo_fold_max=2 ** max(deletions) if key == 'cell' else None))
    ordered = sorted(tests, key=lambda item: item['p_exact'])
    adjusted = 0.0
    for i, test in enumerate(ordered):
        adjusted = max(adjusted, min(1.0, (len(ordered) - i) * test['p_exact']))
        test['p_holm'] = adjusted
    return pd.DataFrame(tests), pd.DataFrame(loo)


def group_summaries(assembly, metals):
    states = []
    for keys, group in target_records(assembly).groupby(['phase', 'variant', 'compartment', 'phosphate_group']):
        result = summary(100 * group.dimer_fraction)
        states.append(dict(zip(('phase', 'variant', 'compartment', 'phosphate_group'), keys),
                           unit='percent dimer signal', **result))
    loading = []
    for (phase, variant, matrix), group in target_records(metals).groupby(['phase', 'variant', 'matrix']):
        for ion in ('dy', 'nd'):
            loading.append(dict(phase=phase, matrix=matrix, variant=variant, ion=ion,
                                unit='mol/mol protein', **summary(group[f'{ion}_per_protein'])))
    return pd.DataFrame(states), pd.DataFrame(loading)


def coverage(assembly, metals):
    result = []
    for phase in PHASES:
        a = assembly[assembly.phase.eq(phase) & assembly.within_target]
        m = metals[metals.phase.eq(phase) & metals.within_target]
        labels = sorted(set(a.block) | set(m.block))
        result.append(dict(phase=phase, blocks=','.join(labels), n_blocks=len(labels), n_assembly=len(a),
                           n_metals=len(m), qualified_assembly=int(a.eligibility.eq('Qualified').sum()),
                           qualified_metals=int(m.eligibility.eq('Qualified').sum())))
    return pd.DataFrame(result)


def reconcile(source, tables, assembly, metals, blocks, effects, counts, predictions):
    """Compare recomputed output with cached formulas and displayed manuscript cells."""
    checks = []

    def compare(book, sheet, cell, measured, precision=None, reference=None):
        entered = book[sheet][cell].value if reference is None else reference
        numeric = isinstance(measured, (float, int, np.number)) and pd.notna(measured)
        if numeric and isinstance(entered, (int, float)):
            tolerance = 1e-8 if precision is None else .5 * 10. ** -precision + 1e-12
            difference = float(measured) - entered
            matches = abs(difference) <= tolerance
        else:
            difference = None
            matches = measured == entered or (pd.isna(measured) and pd.isna(entered))
        checks.append(dict(file=SOURCE if book is source else TABLES, sheet=sheet, cell=cell,
                           supplied=entered, recomputed=measured, difference=difference,
                           matches=bool(matches)))

    for df, sheet, columns in [
        (assembly, 'Assembly', {'N': 'dimer_fraction', 'O': 'eligibility'}),
        (metals, 'Metals', {'S': 'bound_dy_nd', 'T': 'pool_dy_nd', 'U': 'enrichment',
                            'V': 'eligibility', 'X': 'dy_per_protein', 'Y': 'nd_per_protein'})]:
        for row in df.itertuples():
            for col, field in columns.items():
                compare(source, sheet, f'{col}{row.source_row}', getattr(row, field))
    by_block = blocks.set_index('block')
    sheet = 'Block contrasts'
    for i in range(8, source[sheet].max_row + 1):
        block = source[sheet][f'A{i}'].value
        if block not in by_block.index:
            continue
        for col, field in zip('DEFGHIJKLMNOPQR', BLOCK_KEYS):
            value = by_block.loc[block, field]
            compare(source, sheet, f'{col}{i}', value)

    result_keys = ['wt_low', 'cell', 'wt_interaction', 'double_low', 'double_interaction',
                   'soluble', 'cell_minus_soluble', 'holdout', 'simple_error', 'augmented_error',
                   'error_difference', 'wt_low', 'cell']
    estimates = effects.set_index(['phase', 'contrast'])
    sheet = 'Results'
    for i, key in enumerate(result_keys, 8):
        phase = source[sheet][f'B{i}'].value
        for col, field in zip('DEFGH', ('n', 'mean', 'sd', 'ci_low', 'ci_high')):
            compare(source, sheet, f'{col}{i}', estimates.loc[(phase, key), field])
    for i, key in [(27, 'simple_correct'), (28, 'augmented_correct')]:
        for col, field in [('D', 'n'), ('E', 'mean')]:
            compare(source, sheet, f'{col}{i}', estimates.loc[('Holdout', key), field])
    for i, key in [(33, 'cell'), (34, 'soluble'), (35, 'holdout')]:
        phase = source[sheet][f'B{i}'].value
        for col, field in zip('DEFG', ('n', 'fold', 'fold_low', 'fold_high')):
            compare(source, sheet, f'{col}{i}', estimates.loc[(phase, key), field])

    sheet = 'Block calculations'
    for i, key in list(enumerate(BLOCK_KEYS[:9], 6)) + list(enumerate(BLOCK_KEYS[9:], 18)):
        phase, prefix = ('Confirm', 'C') if i <= 14 else ('Holdout', 'H')
        for block_no, col in enumerate('CDEFGH', 1):
            compare(tables, sheet, f'{col}{i}', by_block.loc[f'{prefix}{block_no:02}', key])
        for col, field in zip('IJK', ('mean', 'ci_low', 'ci_high')):
            compare(tables, sheet, f'{col}{i}', estimates.loc[(phase, key), field])

    sheet = 'T1 Assay coverage'
    for i, row in enumerate(counts.itertuples(), 6):
        compare(tables, sheet, f'C{i}', row.n_assembly)
        compare(tables, sheet, f'D{i}', row.n_metals)
    sheet = 'T2 Paired effects'
    for i, key in enumerate(result_keys[:7], 6):
        estimate = estimates.loc[('Confirm', key)]
        precision = 3 if key in LOG_RATIOS else 1
        compare(tables, sheet, f'C{i}', estimate['mean'], precision)
        # The original manuscript workbook stores both rounded limits in a text cell.
        bounds = tables[sheet][f'D{i}'].value.split(' to ')
        for bound, field in zip(bounds, ('ci_low', 'ci_high')):
            compare(tables, sheet, f'D{i}', estimate[field], precision, float(bound))
    sheet = 'T3 Holdout predictions'
    for i, (model, prediction) in enumerate(predictions.items(), 6):
        compare(tables, sheet, f'B{i}', prediction)
        compare(tables, sheet, f'C{i}', estimates.loc[('Holdout', model.lower() + '_error'), 'mean'], 3)
        scores = by_block[model.lower() + '_correct'].dropna()
        compare(tables, sheet, f'D{i}', f'{int(scores.sum())}/{len(scores)}')
    return pd.DataFrame(checks)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=ROOT / 'data')
    parser.add_argument('--results-dir', type=Path, default=ROOT / 'results')
    args = parser.parse_args()
    source_path = args.data_dir / SOURCE
    tables_path = args.data_dir / TABLES
    source = load_workbook(source_path, data_only=True)
    tables = load_workbook(tables_path, data_only=True)
    lock = source['Prediction lock']
    targets = {'Pilot': 3, 'Confirm': lock['B8'].value, 'Holdout': lock['B9'].value}
    predictions = {'Simple': lock['B17'].value, 'Augmented': lock['B18'].value}
    assembly, empty_a = assay_rows(source['Assembly'], targets, True)
    metals, empty_m = assay_rows(source['Metals'], targets, False)
    ids = pd.concat([assembly.source_id, metals.source_id]).dropna()
    if ids.duplicated().any():
        raise ValueError('Repeated source IDs in entered assays.')
    blocks = compute_blocks(assembly, metals, predictions)
    counts = coverage(assembly, metals)
    effects = effects_summary(blocks)
    tests, loo = sensitivity(blocks)
    conditions, loadings = group_summaries(assembly, metals)
    checks = reconcile(source, tables, assembly, metals, blocks, effects, counts, predictions)
    fingerprints = {path.name: sha256(path) for path in (source_path, tables_path)}
    historical_id = re.search(r'[0-9a-f]{64}', tables['Block calculations']['A30'].value).group()
    ranges = target_records(assembly).query("phase == 'Confirm'").groupby('phosphate_group').phosphate_mM
    assay_nums = [assembly.loc[:, ASM_FIELDS[5:8]], metals.loc[:, (*MET_FIELDS[4:13], 'recovered_protein_nM')]]
    loq_ok = [int((metals[k] > metals[limit]).sum()) for k, limit in METAL_PAIRS]
    qc_flags = pd.concat([assembly.loc[:, ASM_FIELDS[8:12]].stack(), metals.loc[:, MET_FIELDS[13:17]].stack()])
    audit = {
        'input_sha256': fingerprints,
        'source_sha256_cited_in_original_manuscript_tables': historical_id,
        'cited_sha256_matches_supplied_assay_workbook': fingerprints[SOURCE] == historical_id,
        'targets_blocks': targets, 'empty_assembly_slots': dict(empty_a), 'empty_metal_slots': dict(empty_m),
        'populated_reserve_rows': int((~assembly.within_target).sum() + (~metals.within_target).sum()),
        'distinct_assay_ids': ids.nunique(), 'exp_prefix_assay_ids': int(ids.str.startswith('EXP-').sum()),
        'filled_numeric_assay_inputs': int(sum(df.notna().sum().sum() for df in assay_nums)),
        'qc_flags': {str(flag): int(n) for flag, n in qc_flags.value_counts().items()},
        'metal_concentrations_above_row_specific_loq': sum(loq_ok),
        'total_metal_concentrations': int(metals.loc[:, MET_FIELDS[5:9]].count().sum()),
        'confirmatory_assembly_external_phosphate_mM': {
            key: dict(min=float(vals.min()), max=float(vals.max()), n=len(vals)) for key, vals in ranges},
        'recorded_model_lock': dict(archive_accession=lock['B11'].value,
                                    locked=lock['B12'].value.isoformat(), unblinded=lock['B13'].value.isoformat(),
                                    timezone=lock['B14'].value, simple=lock['B15'].value,
                                    augmented=lock['B16'].value),
        'reconciliation_comparisons': len(checks), 'reconciliation_mismatches': int((~checks.matches).sum()),
        'interpretation': [
            'The outline reports that all 696 numeric assay inputs previously had SIM identifiers. '
            'The earlier workbook, underlying instrument records and culture crosswalk are absent.',
            'The manuscript tables cite a different workbook fingerprint. Their numerical cells are '
            'checked against recalculations from the supplied assay workbook.',
            'QC decisions were entered in the supplied workbook. Verification against original control '
            'measurements requires those records.',
            'The recorded timestamps describe a single held-out sequence. The independent archive, '
            'fixed model specifications and blind key were unavailable.'
        ]
    }
    outputs = dict(assembly=assembly, metals=metals, coverage=counts, blocks=blocks, effects=effects,
                   sensitivity=tests, leave_one_out=loo, loadings=loadings, assembly_conditions=conditions,
                   forecasts=pd.DataFrame(predictions.items(), columns=['model', 'prediction']),
                   reconciliation=checks)
    args.results_dir.mkdir(exist_ok=True, parents=True)
    for name, data in outputs.items():
        data.to_csv(args.results_dir / (name + '.csv'), index=False)
    (args.results_dir / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n', encoding='utf-8')
    if not checks.matches.all():
        raise ValueError('Workbook reconciliation differences found. See results/reconciliation.csv.')
    print(f'Recomputed {len(assembly)} assembly and {len(metals)} metal records. '
          f'{len(checks)} comparisons agreed at the reported precision.')


if __name__ == '__main__':
    main()

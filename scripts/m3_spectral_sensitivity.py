"""Audit window width and transfer to existing reserved sensitivity cohorts."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path, PureWindowsPath
import subprocess
import sys

import numpy as np
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from bioinformatics.m2_pf00741 import csv_rows
from features.spectral_windows import accepted_reference_mapping, build_window_features
from models.spectral_validation import _balanced_weights
from scripts import m3_spectral as spectral
from scripts.m3_compare_spectral import (
    UnusableSpectralPartition, absolute_position_errors, archive_numbering, hierarchical_partition,
)
from scripts.m3_spectral_alpha1 import checked_csv
from scripts.m3_spectral_sensitivity_inputs import FREEZE_PATH, SENSITIVITY_COUNTS, heldout_records


WIDTHS = (8, 10, 12, 15)


def read_embeddings(directory, records, digest, revision):
    manifest = checked_csv(directory / 'embedding_manifest.csv', digest)
    by_id = {row['internal_id']: row for row in records}
    if len(manifest) != len(by_id) or {r['internal_id'] for r in manifest} != set(by_id):
        raise ValueError('Embedding manifest differs from cohort')
    embeddings = {}
    for row in manifest:
        sid = row['internal_id']
        original = by_id[sid]
        if any(row[key] != original[key] for key in ('sequence_sha256', 'split', 'analysis_cohort')):
            raise ValueError(f'Unexpected embedding provenance: {sid}')
        parts = PureWindowsPath(row['embedding_path']).parts
        if 'cache' not in parts or '..' in parts:
            raise ValueError('Expected embedded data under cache/')
        path = directory.joinpath(*parts[parts.index('cache'):])
        if spectral.sha256_file(path) != row['embedding_sha256']:
            raise ValueError(f'Cache digest mismatch: {sid}')
        with np.load(path, allow_pickle=False) as data:
            if str(data['sequence_sha256']) != row['sequence_sha256'] or str(data['model_revision']) != revision:
                raise ValueError(f'Unexpected embedding archive: {sid}')
            embeddings[sid] = data['residue_embedding']
    return embeddings


def as_mapping(rows):
    mappings = defaultdict(dict)
    for row in rows:
        if row['reference_position']:
            mappings[row['internal_id']][int(row['raw_position'])] = int(row['reference_position'])
    return dict(mappings)


def read_primary(args, split, records, lock, config, revision):
    spec = lock[split]
    bundle = getattr(args, split)
    centered, rows = spectral.load_bundle(
        bundle / 'features.npz', bundle / spec['window_table'],
        dict(spec, feature_schema=config['feature_schema']), config, fitting=split == 'discovery',
        prediction_splits=frozenset({'validation'}))
    mappings = as_mapping(checked_csv(getattr(args, split + '_mapping'), spec['mapping_sha256']))
    embeddings = read_embeddings(getattr(args, split + '_embeddings'), records,
                                 spec['embedding_manifest_sha256'], revision)
    anchors = {sid: {ref - 10: raw for raw, ref in mapping.items() if 11 <= ref <= 49}
               for sid, mapping in mappings.items()}
    return (records, embeddings, anchors, mappings), (rows, centered)


def read_sensitivity(args, records, frozen):
    for field in ('coordinates', 'reference'):
        if spectral.sha256_file(getattr(args, field)) != frozen['inputs_sha256'][field]:
            raise ValueError(f'Mismatched frozen {field}')
    ref_rows = csv_rows(args.reference, {'deposited_position', 'residue', 'hmm_match_state'})
    if [int(r['deposited_position']) for r in ref_rows] != list(range(1, 89)):
        raise ValueError('Unexpected reference numbering')
    reference = ''.join(row['residue'] for row in ref_rows)
    receipt = spectral.read_json(args.sensitivity_embeddings / 'receipt.json')
    if receipt['freeze_sha256'] != spectral.sha256_file(FREEZE_PATH) or receipt['counts'] != SENSITIVITY_COUNTS:
        raise ValueError('Sensitivity embedding receipt does not match this protocol')
    embeddings = read_embeddings(args.sensitivity_embeddings, records, receipt['manifest_sha256'],
                                 frozen['esm']['revision'])
    by_id = {row['internal_id']: row for row in records}
    anchors = defaultdict(dict)
    for row in csv_rows(args.coordinates, {'internal_id', 'raw_position', 'hmm_match_state', 'residue',
                                           'sequence_sha256', 'split', 'analysis_cohort'}):
        sid = row['internal_id']
        if sid not in by_id or not row['hmm_match_state']:
            continue
        source = by_id[sid]
        position, state = int(row['raw_position']), int(row['hmm_match_state'])
        if (any(source[key] != row[key] for key in ('sequence_sha256', 'split', 'analysis_cohort'))
                or not 1 <= position <= len(source['sequence'])
                or source['sequence'][position - 1] != row['residue'] or state in anchors[sid]):
            raise ValueError(f'Invalid sensitivity HMM anchor: {sid}')
        anchors[sid][state] = position
    eligible = [row for row in records if len(anchors[row['internal_id']]) >= 20]
    mappings = {}
    for row in eligible:
        sid = row['internal_id']
        mappings[sid], _ = accepted_reference_mapping(row['sequence'], anchors[sid], reference)
    coverage = {sid: len(anchors[sid]) for sid in by_id}
    return (eligible, embeddings, anchors, mappings), coverage


def window_key(row):
    return row['internal_id'], int(row['raw_start']), int(row['raw_end'])


def build_width(sources, width, config):
    minimum = (4 * width + 4) // 5
    rows, features, all_rows = build_window_features(
        *sources, width=width, step=config['window_step'], min_accepted=minimum)
    return rows, features, len(all_rows)


def reproduce_original(candidate, original):
    generated_rows, generated, _ = candidate
    expected_rows, expected = original
    keys = {window_key(row): i for i, row in enumerate(generated_rows)}
    if keys.keys() != {window_key(row) for row in expected_rows}:
        raise ValueError('Width 10 window keys differ from archive')
    for row in expected_rows:
        other = generated_rows[keys[window_key(row)]]
        if other['reference_positions'] != row['reference_positions'] or other['fragment'] != row['fragment']:
            raise ValueError('Width 10 coordinate or sequence identity differs from archive')
    if not np.array_equal(generated[[keys[window_key(row)] for row in expected_rows]], expected):
        raise ValueError('Width 10 centered features differ from archive')
    return expected_rows, expected, candidate[2]


def weighted_error(rows, errors, indices):
    return float(_balanced_weights(rows, indices) @ errors[indices]) if len(indices) else None


def count_cohorts(records, rows, errors, predicted, coverage, all_window_counts):
    by_id = {row['internal_id']: row for row in records}
    output = []
    for cohort in ('primary', *SENSITIVITY_COUNTS):
        members = [row for row in records if row['analysis_cohort'] == cohort]
        indices = np.array([i for i, row in enumerate(rows)
                            if by_id[row['internal_id']]['analysis_cohort'] == cohort], dtype=int)
        mapped = {rows[i]['internal_id'] for i in indices}
        counts = np.bincount(predicted[indices], minlength=6)
        output.append(dict(
            cohort=cohort, sequences=len(members), groups=len({r['homology_cluster'] for r in members}),
            with_enough_hmm_anchors=sum(coverage[r['internal_id']] >= 20 for r in members) if cohort != 'primary' else len(members),
            with_eligible_windows=len(mapped), eligible_windows=len(indices), total_windows=all_window_counts[cohort],
            groups_with_eligible_windows=len({by_id[sid]['homology_cluster'] for sid in mapped}),
            midpoint_mae=weighted_error(rows, errors, indices),
            **{f'cluster{label}_windows': int(n) for label, n in enumerate(counts)}))
    return output


def main(args):
    frozen = spectral.read_json(FREEZE_PATH)
    lock = spectral.read_json(ROOT / 'configs/m3_spectral_alpha1.json')
    config = spectral.read_json(ROOT / 'configs/m3_spectral_k12.json')
    comparison = spectral.read_json(ROOT / 'configs/m3_spectral_comparison.json')
    discovery, validation, sensitivity = heldout_records(args.metadata, args.split_manifest, frozen)
    special, coverage = read_sensitivity(args, sensitivity, frozen)
    revision = frozen['esm']['revision']
    train, original_train = read_primary(args, 'discovery', discovery, lock, config, revision)
    evaluation, original_eval = read_primary(args, 'validation', validation, lock, config, revision)
    args.output.mkdir(parents=True, exist_ok=False)

    windows = {w: (build_width(train, w, config), build_width(evaluation, w, config)) for w in WIDTHS}
    windows[10] = (reproduce_original(windows[10][0], original_train), reproduce_original(windows[10][1], original_eval))
    shared_starts = set.intersection(*[{window_key(row)[:2] for row in ev[0]} for _, ev in windows.values()])
    special_rows, special_x, _ = build_width(special, 10, config)
    groups = sorted({row['homology_cluster'] for row in discovery})
    subsets = {seed: np.random.default_rng(seed).choice(groups, comparison['training_groups'], replace=False)
               for seed in comparison['seeds']}
    summaries, pairs, failures = [], [], {}
    # Run the archived baseline first. A failed alternative still has measured
    # coverage and can still be evaluated for subsample fit availability.
    for width in (10, *(w for w in WIDTHS if w != 10)):
        (train_rows, train_x, train_total), (rows, x, eval_total) = windows[width]
        combined = np.concatenate([x, special_x]) if width == 10 else x
        errors = None
        try:
            train_labels, combined_labels = hierarchical_partition(train_x, combined)
        except UnusableSpectralPartition as error:
            if width == 10:
                raise
            failures[f'{width}:full'] = str(error)
            print(f'WIDTH {width} full fit failed: {error}', flush=True)
        else:
            labels = combined_labels[:len(rows)]
            errors = absolute_position_errors(train_rows, rows, train_labels, labels)
            print(f'WIDTH {width} full fit complete', flush=True)
        if width == 10:
            train_labels, labels = archive_numbering((train_labels, labels), comparison['archived']['hierarchical6'])
            region_map = {int(before): int(after) for before, after in zip(combined_labels[:len(rows)], labels)}
            special_labels = np.array([region_map[int(label)] for label in combined_labels[len(rows):]], dtype=int)
            cohort_rows = rows + special_rows
            cohort_labels = np.concatenate([labels, special_labels])
            errors = absolute_position_errors(train_rows, cohort_rows, train_labels, cohort_labels)
            all_window_counts = Counter()
            for record in sensitivity:
                count = max(0, (int(record['sequence_length']) - 10) // config['window_step'] + 1)
                all_window_counts[record['analysis_cohort']] += count
            all_window_counts['primary'] = eval_total
            spectral.write_csv(args.output / 'sensitivity_cohorts.csv',
                               count_cohorts(validation + sensitivity, cohort_rows, errors, cohort_labels,
                                             coverage, all_window_counts))
            accepted_counts = Counter(window['internal_id'] for window in special_rows)
            spectral.write_csv(args.output / 'sensitivity_coverage.csv', [
                {'internal_id': row['internal_id'], 'analysis_cohort': row['analysis_cohort'],
                 'hmm_anchors': coverage[row['internal_id']], 'eligible_windows': accepted_counts[row['internal_id']]}
                for row in sensitivity])
            errors = errors[:len(rows)]
        common = np.array([i for i, row in enumerate(rows) if window_key(row)[:2] in shared_starts], dtype=int)
        train_groups = np.array([row['homology_cluster'] for row in train_rows])
        fitted = {}
        for seed, subset in subsets.items():
            retained = np.isin(train_groups, subset)
            try:
                _, fitted[seed] = hierarchical_partition(train_x[retained], x)
            except UnusableSpectralPartition as error:
                failures[f'{width}:{seed}'] = str(error)
            print(f'WIDTH {width} REFIT {seed}', flush=True)
        scores = [dict(width=width, seed_a=a, seed_b=b, ari=adjusted_rand_score(fitted[a], fitted[b]),
                       common_start_ari=adjusted_rand_score(fitted[a][common], fitted[b][common]))
                  for a, b in combinations(fitted, 2)]
        pairs.extend(scores)
        summaries.append(dict(
            width=width, step=config['window_step'], minimum_mapped=(4 * width + 4) // 5,
            discovery_eligible_windows=len(train_rows), discovery_all_windows=train_total,
            validation_eligible_windows=len(rows), validation_all_windows=eval_total,
            validation_sequences=len({row['internal_id'] for row in rows}),
            validation_groups=len({row['homology_cluster'] for row in rows}),
            common_start_windows=len(common), successful_refits=len(fitted),
            full_fit_succeeded=errors is not None,
            midpoint_mae=weighted_error(rows, errors, np.arange(len(rows))) if errors is not None else None,
            common_start_mae=weighted_error(rows, errors, common) if errors is not None else None,
            median_ari=float(np.median([row['ari'] for row in scores])) if scores else None,
            common_start_median_ari=float(np.median([row['common_start_ari'] for row in scores])) if scores else None))
        # Write progress after each width, retaining completed arms on failure.
        spectral.write_csv(args.output / 'widths.csv', sorted(summaries, key=lambda row: row['width']))
        spectral.write_csv(args.output / 'width_pairwise.csv', pairs)
    spectral.write_json(args.output / 'receipt.json', {
        'code_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'widths': WIDTHS, 'same_raster_start_comparison': True, 'width10_archive_verified': True,
        'fit_failures': failures, 'sensitivity_manifest_sha256':
        spectral.sha256_file(args.sensitivity_embeddings / 'embedding_manifest.csv'),
        'validation_policy_sha256': spectral.sha256_file(FREEZE_PATH),
        'comparison_config_sha256': spectral.sha256_file(ROOT / 'configs/m3_spectral_comparison.json'),
        'input_lock_sha256': spectral.sha256_file(ROOT / 'configs/m3_spectral_alpha1.json'),
        'output_sha256': {path.name: spectral.sha256_file(path) for path in sorted(args.output.glob('*.csv'))},
    })


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for split in ('discovery', 'validation'):
        for suffix in ('', '-mapping', '-embeddings'):
            parser.add_argument('--' + split + suffix, type=Path, required=True)
    for option in ('sensitivity-embeddings', 'metadata', 'split-manifest', 'coordinates', 'reference', 'output'):
        parser.add_argument('--' + option, type=Path, required=True)
    with threadpool_limits(limits=3):
        main(parser.parse_args())

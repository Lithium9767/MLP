"""Compare input representations under the existing six-region spectral protocol."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
import platform
import sys
from pathlib import Path, PureWindowsPath

import numpy as np
import scipy
import sklearn
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from features.spectral_windows import CANONICAL, load_primary_records
from models.spectral_validation import _balanced_weights
from scripts import m3_spectral as spectral
from scripts.m3_compare_spectral import (
    UnusableSpectralPartition, absolute_position_errors, archive_numbering, hierarchical_partition,
)
from scripts.m3_spectral_alpha1 import checked_csv


COMPONENTS = {'composition': 19, 'esm_mean': 20, 'esm_centered': 20}
ORDER_SEEDS = (9201, 9202, 9203)


def recover_representations(args, split, lock, config, frozen):
    spec = lock[split]
    bundle = getattr(args, split)
    centered, rows = spectral.load_bundle(
        bundle / 'features.npz', bundle / spec['window_table'],
        dict(spec, feature_schema=config['feature_schema']), config, fitting=split == 'discovery',
        prediction_splits=frozenset({'validation'}))
    cohort = load_primary_records(args.metadata, args.split_manifest, split)
    records = {row['internal_id']: row for row in cohort}
    mapping_rows = checked_csv(getattr(args, split + '_mapping'), spec['mapping_sha256'])
    anchors = defaultdict(list)
    for row in mapping_rows:
        if row['reference_position'] and 11 <= int(row['reference_position']) <= 49:
            anchors[row['internal_id']].append(int(row['raw_position']))

    embeddings = getattr(args, split + '_embeddings')
    manifest_rows = checked_csv(embeddings / 'embedding_manifest.csv', spec['embedding_manifest_sha256'])
    manifest = {row['internal_id']: row for row in manifest_rows}
    if len(manifest) != len(manifest_rows) or manifest.keys() != records.keys():
        raise ValueError(f'Embedding manifest does not cover the frozen {split} cohort')
    by_sequence = defaultdict(list)
    for index, row in enumerate(rows):
        by_sequence[row['internal_id']].append(index)

    composition = np.empty((len(rows), len(CANONICAL)))
    raw = np.empty_like(centered)
    rebuilt = np.empty_like(centered)
    revision = frozen['esm']['revision']
    for sid, record in records.items():
        saved = manifest[sid]
        parts = PureWindowsPath(saved['embedding_path']).parts
        if 'cache' not in parts or '..' in parts:
            raise ValueError(f'Invalid embedding cache path for {sid}')
        sequence = record['sequence']
        path = embeddings.joinpath(*parts[parts.index('cache'):])
        if spectral.sha256_file(path) != saved['embedding_sha256'] or any(
            saved[field] != record[field] for field in ('sequence_sha256', 'sequence_length', 'split', 'analysis_cohort')
        ):
            raise ValueError(f'Embedding receipt mismatch for {sid}')
        with np.load(path, allow_pickle=False) as archive:
            embedding = archive['residue_embedding']
            if (str(archive['sequence_sha256']) != record['sequence_sha256']
                    or str(archive['model_revision']) != revision
                    or embedding.shape != (len(sequence), frozen['esm']['dimension'])
                    or not np.isfinite(embedding).all()
                    or not np.array_equal(embedding.mean(axis=0), archive['full_length_mean'])):
                raise ValueError(f'Embedding content mismatch for {sid}')
        core_positions = sorted(set(anchors[sid]))
        if len(core_positions) < 20 or not 1 <= core_positions[0] <= core_positions[-1] <= len(sequence):
            raise ValueError(f'Invalid HMM core for {sid}')
        background = embedding[np.asarray(core_positions) - 1].mean(axis=0)
        for index in by_sequence[sid]:
            row = rows[index]
            start, end = int(row['raw_start']) - 1, int(row['raw_end'])
            fragment = sequence[start:end]
            if (fragment != row['fragment'] or any(row[field] != record[field]
                for field in ('sequence_sha256', 'homology_cluster', 'sequence_length'))):
                raise ValueError(f'Window identity differs from frozen split or sequence for {sid}')
            composition[index] = [fragment.count(aa) / len(fragment) for aa in sorted(CANONICAL)]
            raw[index] = embedding[start:end].mean(axis=0)
            rebuilt[index] = raw[index] - background
    if not np.array_equal(rebuilt, centered):
        raise ValueError(f'Reconstructed centered features differ from the {split} archive')
    return {'composition': composition, 'esm_mean': raw, 'esm_centered': centered}, rows, records, anchors


def genus(organism):
    words = organism.strip().split()
    if words and words[0] == 'Candidatus':
        words = words[1:]
    if not words or words[0].lower() in {'uncultured', 'unclassified', 'unknown', 'environmental', 'bacterium', 'archaeon'}:
        return 'missing_or_unspecified'
    return words[0]


def validation_strata(records, anchors, rows):
    """Use the organism name as a genus proxy, with small strata pooled by group support."""
    genus_groups = defaultdict(set)
    for record in records.values():
        genus_groups[genus(record['organism'])].add(record['homology_cluster'])

    def memberships(record):
        length = int(record['sequence_length'])
        tail = length - max(anchors[record['internal_id']])
        group = genus(record['organism'])
        if group != 'missing_or_unspecified' and len(genus_groups[group]) < 8:
            group = 'other_named_genera'
        return (
            ('length', '<=100' if length <= 100 else '101-130' if length <= 130 else '>130'),
            ('residues_after_hmm_core', '<=30' if tail <= 30 else '31-70' if tail <= 70 else '>70'),
            ('organism_genus_proxy', group),
        )

    populations, windows = defaultdict(set), defaultdict(list)
    for sid, record in records.items():
        for key in memberships(record):
            populations[key].add(sid)
    for index, row in enumerate(rows):
        for key in memberships(records[row['internal_id']]):
            windows[key].append(index)
    return populations, windows


def fit_representations(training, validation, keep, diagnostics, failures=None):
    partitions = {}
    for method, components in COMPONENTS.items():
        nodes = []
        diagnostics[method] = nodes
        try:
            partitions[method] = hierarchical_partition(training[method][keep], validation[method],
                                                         pca_components=components, diagnostics=nodes)
        except UnusableSpectralPartition as error:
            if failures is None:
                raise
            failures[method] = str(error)
    return partitions


def main(args):
    lock = spectral.read_json(ROOT / 'configs/m3_spectral_alpha1.json')
    config = spectral.read_json(ROOT / 'configs/m3_spectral_k12.json')
    frozen = spectral.read_json(ROOT / 'configs/m3_spectral_validation_freeze.json')
    comparison = spectral.read_json(ROOT / 'configs/m3_spectral_comparison.json')
    for field in ('metadata', 'split_manifest'):
        if spectral.sha256_file(getattr(args, field)) != frozen['inputs_sha256'][field]:
            raise ValueError(f'Mismatched frozen {field}')
    training, discovery, discovery_records, _ = recover_representations(args, 'discovery', lock, config, frozen)
    validation, evaluation, validation_records, anchors = recover_representations(args, 'validation', lock, config, frozen)
    for field in ('internal_id', 'sequence_sha256', 'homology_cluster'):
        if ({row[field] for row in discovery_records.values()} &
                {row[field] for row in validation_records.values()}):
            raise ValueError(f'The primary cohorts overlap on {field}')

    args.output.mkdir(parents=True, exist_ok=False)
    diagnostics = {'full': {}}
    full = fit_representations(training, validation, slice(None), diagnostics['full'])
    full['esm_centered'] = archive_numbering(full['esm_centered'], comparison['archived']['hierarchical6'])
    saved_labels = {f'full_{name}_{split}': labels
                    for name, pair in full.items()
                    for split, labels in zip(('discovery', 'validation'), pair)}
    np.savez_compressed(args.output / 'full_labels.npz', **saved_labels)
    print('Full-data fits complete. Centered assignments verified against both archived vectors.', flush=True)
    groups = np.array([row['homology_cluster'] for row in discovery])
    unique = np.unique(groups)
    refits, failures = {}, {}
    for seed in comparison['seeds']:
        subset = np.random.default_rng(seed).choice(unique, comparison['training_groups'], replace=False)
        diagnostics[str(seed)] = {}
        failures[seed] = {}
        refits[seed] = fit_representations(training, validation, np.isin(groups, subset),
                                           diagnostics[str(seed)], failures[seed])
        labels = {method: partition[1] for method, partition in refits[seed].items()}
        np.savez_compressed(args.output / f'validation_labels_{seed}.npz', **labels)
        spectral.write_json(args.output / 'refit_failures.json', failures)
        print(f'Completed group refit {seed}; failed arms: {failures[seed]}', flush=True)

    pairs = [
        dict(seed_a=first, seed_b=second, **{
            method: adjusted_rand_score(refits[first][method][1], refits[second][method][1])
            if method in refits[first] and method in refits[second] else None
            for method in COMPONENTS})
        for first, second in combinations(refits, 2)
    ]
    common_pairs = [row for row in pairs if all(row[method] is not None for method in COMPONENTS)]
    population, strata = validation_strata(validation_records, anchors, evaluation)
    all_indices = np.arange(len(evaluation))
    order_rows, strata_rows = [], []
    summary = dict(
        discovery_sequences=len(discovery_records), discovery_windows=len(discovery),
        discovery_groups=len(unique), validation_sequences=len(validation_records),
        validation_windows=len(evaluation), validation_groups=len({r['homology_cluster'] for r in evaluation}),
        refits=len(refits), pair_comparisons=len(pairs), common_pair_comparisons=len(common_pairs),
        failed_refits={seed: error for seed, error in failures.items() if error},
        composition_unique_discovery=len(np.unique(training['composition'], axis=0)),
        centered_archive_verified=True, methods={},
        software=dict(python=platform.python_version(), numpy=np.__version__,
                      scipy=scipy.__version__, scikit_learn=sklearn.__version__))
    for method, (trained, predicted) in full.items():
        errors = absolute_position_errors(discovery, evaluation, trained, predicted)
        scores = [row[method] for row in pairs if row[method] is not None]
        common_scores = [row[method] for row in common_pairs]
        summary['methods'][method] = dict(
            successful_refits=sum(method in run for run in refits.values()),
            median_ari=float(np.median(scores)) if scores else None,
            min_ari=min(scores, default=None), max_ari=max(scores, default=None),
            common_median_ari=float(np.median(common_scores)) if common_scores else None,
            midpoint_mae=float(_balanced_weights(evaluation, all_indices) @ errors),
            pca_components=COMPONENTS[method])
        for (factor, name), sids in sorted(population.items()):
            indices = np.array(strata[(factor, name)], dtype=int)
            covered = {evaluation[i]['internal_id'] for i in indices}
            strata_rows.append(dict(
                representation=method, factor=factor, stratum=name, eligible_sequences=len(sids),
                mapped_sequences=len(covered), windows=len(indices),
                groups=len({validation_records[sid]['homology_cluster'] for sid in covered}),
                midpoint_mae=float(_balanced_weights(evaluation, indices) @ errors[indices]) if len(indices) else None))

    # Composition can have ties even when entire feature vectors differ.
    # Change only training row order, keeping its membership and evaluation rows fixed.
    method = 'composition'
    for seed in ORDER_SEEDS:
        order = np.random.default_rng(seed).permutation(len(discovery))
        nodes = []
        diagnostics[f'composition_order_{seed}'] = nodes
        order_row = dict(seed=seed, ari_against_original=None, midpoint_mae=None, failure=None)
        try:
            trained, predicted = hierarchical_partition(training[method][order], validation[method],
                                                          pca_components=COMPONENTS[method], diagnostics=nodes)
        except UnusableSpectralPartition as error:
            order_row['failure'] = str(error)
        else:
            errors = absolute_position_errors([discovery[i] for i in order], evaluation, trained, predicted)
            order_row.update(ari_against_original=adjusted_rand_score(full[method][1], predicted),
                             midpoint_mae=float(_balanced_weights(evaluation, all_indices) @ errors))
        order_rows.append(order_row)
        print(f'Completed composition row-order check {seed}', flush=True)

    spectral.write_csv(args.output / 'paired_refits.csv', pairs)
    spectral.write_csv(args.output / 'validation_strata.csv', strata_rows)
    spectral.write_csv(args.output / 'composition_order.csv', order_rows)
    spectral.write_json(args.output / 'fit_diagnostics.json', diagnostics)
    spectral.write_json(args.output / 'summary.json', summary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for split in ('discovery', 'validation'):
        for suffix in ('', '-mapping', '-embeddings'):
            parser.add_argument('--' + split + suffix, type=Path, required=True)
    for option in ('metadata', 'split-manifest', 'output'):
        parser.add_argument('--' + option, type=Path, required=True)
    with threadpool_limits(limits=3):
        main(parser.parse_args())

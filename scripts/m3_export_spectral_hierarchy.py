"""Export the discovery-fitted hierarchy and verify its archived transfer."""
import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from models.spectral_regions import load_model, save_model
from scripts import m3_spectral as spectral
from scripts.m3_compare_spectral import archive_numbering, fit_hierarchy, predict_hierarchy


def load_reference_windows(folder, split, settings, config):
    section = settings[split]
    return spectral.load_bundle(
        folder / 'features.npz', folder / section['window_table'],
        dict(section, feature_schema=config['feature_schema']), config, fitting=split == 'discovery',
        prediction_splits=frozenset({'validation'}))


def predict_exported(directory, features, feature_schema):
    """Predict on independently prepared features using the saved four nodes."""
    manifest = spectral.read_json(directory / 'manifest.json')
    if manifest['feature_schema'] != feature_schema:
        raise ValueError('Hierarchy feature schema mismatch')
    files = ('root.npz', 'child0.npz', 'child1.npz', 'child2.npz')
    if set(manifest['model_sha256']) != set(files):
        raise ValueError('Hierarchy model inventory mismatch')
    models = []
    for name in files:
        path = directory / name
        if spectral.sha256_file(path) != manifest['model_sha256'][name]:
            raise ValueError(f'Hierarchy file changed: {name}')
        models.append(load_model(path, expected_schema=feature_schema))
    mapping = np.asarray(manifest['archived_label_by_raw_label'])
    if mapping.shape != (6,) or mapping.dtype.kind not in 'iu' or sorted(mapping) != list(range(6)):
        raise ValueError('Invalid archived label permutation')
    return mapping[predict_hierarchy(models[0], models[1:], features)]


def main(args):
    settings = spectral.read_json(ROOT / 'configs/m3_spectral_alpha1.json')
    config = spectral.read_json(ROOT / 'configs/m3_spectral_k12.json')
    reference = spectral.read_json(ROOT / 'configs/m3_spectral_comparison.json')['archived']['hierarchical6']
    training, train_rows = load_reference_windows(args.discovery, 'discovery', settings, config)
    evaluation, eval_rows = load_reference_windows(args.validation, 'validation', settings, config)
    for field in ('internal_id', 'sequence_sha256', 'homology_cluster'):
        if {row[field] for row in train_rows} & {row[field] for row in eval_rows}:
            raise ValueError(f'Discovery and validation overlap on {field}')
    root, children, train_labels = fit_hierarchy(training)
    validation_labels = predict_hierarchy(root, children, evaluation)
    archived_train, archived_validation = archive_numbering((train_labels, validation_labels), reference)
    sizes = np.bincount(train_labels).tolist()
    numbering = [reference['label_counts'].index(count) for count in sizes]

    args.output.mkdir(parents=True, exist_ok=False)
    digests = {}
    for name, model in zip(('root.npz', 'child0.npz', 'child1.npz', 'child2.npz'), (root, *children)):
        path = args.output / name
        save_model(model, path, config['feature_schema'])
        digests[name] = spectral.sha256_file(path)
    spectral.write_json(args.output / 'manifest.json', {
        'status': 'technical_candidate_pending_project_approval',
        'feature_schema': config['feature_schema'],
        'model_sha256': digests,
        'archived_label_by_raw_label': numbering,
        'discovery_features_sha256': settings['discovery']['features_sha256'],
        'discovery_windows_sha256': settings['discovery']['windows_sha256'],
        'validation_features_sha256': settings['validation']['features_sha256'],
        'validation_windows_sha256': settings['validation']['windows_sha256'],
        'discovery_assignments_sha256': hashlib.sha256(archived_train.astype('uint8').tobytes()).hexdigest(),
        'validation_assignments_sha256': hashlib.sha256(archived_validation.astype('uint8').tobytes()).hexdigest(),
        'export_script_sha256': spectral.sha256_file(Path(__file__)),
        'fitting_script_sha256': spectral.sha256_file(ROOT / 'scripts/m3_compare_spectral.py'),
        'validation_scope': 'Previous reserved cohort; verified export reproduces archived labels',
    })
    actual = predict_exported(args.output, evaluation, config['feature_schema'])
    if not np.array_equal(actual, archived_validation):
        raise ValueError('Loaded hierarchy does not reproduce archived validation assignments')
    print(f'Export verified against all {len(actual)} archived validation assignments.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('discovery', 'validation', 'output'):
        parser.add_argument('--' + option, type=Path, required=True)
    with threadpool_limits(limits=3):
        main(parser.parse_args())

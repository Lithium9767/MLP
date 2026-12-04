"""Prepare source-bound embeddings for the reserved sensitivity cohorts."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from bioinformatics.m2_pf00741 import CANONICAL, csv_rows, sequence_digest
from features.spectral_windows import load_primary_records
from scripts.m3_spectral import read_json, sha256_file, write_csv, write_json
from scripts.m3_spectral_validate import embed_stage


FREEZE_PATH = ROOT / 'configs/m3_spectral_validation_freeze.json'
SENSITIVITY_COUNTS = {
    'sensitivity_partial': 13,
    'sensitivity_partial_and_type_conflict': 13,
    'sensitivity_type_conflict': 78,
}


def heldout_records(metadata, split_manifest, freeze):
    for key, path in (('metadata', metadata), ('split_manifest', split_manifest)):
        if sha256_file(path) != freeze['inputs_sha256'][key]:
            raise ValueError(f'Mismatched frozen {key}')
    discovery = load_primary_records(metadata, split_manifest, 'discovery')
    validation = load_primary_records(metadata, split_manifest, 'validation')
    assignments = csv_rows(split_manifest, {'internal_id', 'split', 'homology_cluster', 'analysis_cohort'})
    sources = {row['internal_id']: row for row in csv_rows(metadata, {
        'internal_id', 'sequence', 'sequence_sha256', 'sequence_length', 'analysis_cohort'})}
    sensitivity = []
    for assignment in sorted(assignments, key=lambda row: row['internal_id']):
        if assignment['split'] != 'validation' or assignment['analysis_cohort'] not in SENSITIVITY_COUNTS:
            continue
        source = sources[assignment['internal_id']]
        sequence = source['sequence']
        if (source['analysis_cohort'] != assignment['analysis_cohort'] or set(sequence) - CANONICAL
                or len(sequence) != int(source['sequence_length'])
                or sequence_digest(sequence) != source['sequence_sha256']):
            raise ValueError(f'Invalid sensitivity sequence: {source["internal_id"]}')
        sensitivity.append({**source, 'split': 'validation', 'homology_cluster': assignment['homology_cluster']})
    for name, count in SENSITIVITY_COUNTS.items():
        if sum(row['analysis_cohort'] == name for row in sensitivity) != count:
            raise ValueError(f'Unexpected sensitivity count: {name}')
    for key in ('internal_id', 'sequence_sha256', 'homology_cluster'):
        if {row[key] for row in discovery} & {row[key] for row in validation + sensitivity}:
            raise ValueError(f'Discovery overlaps reserved cohorts on {key}')
    return discovery, validation, sensitivity


def main(args):
    freeze = read_json(FREEZE_PATH)
    _, _, records = heldout_records(args.metadata, args.split_manifest, freeze)
    args.output.mkdir(parents=True, exist_ok=False)
    # The original embedding helper emits primary tags. Replace the tags using
    # the audited source rows before publishing a manifest for this experiment.
    summary = embed_stage(args, freeze, records)
    manifest = args.output / 'embedding_manifest.csv'
    rows = csv_rows(manifest, {'internal_id', 'analysis_cohort'})
    cohort_by_id = {row['internal_id']: row['analysis_cohort'] for row in records}
    if set(cohort_by_id) != {row['internal_id'] for row in rows}:
        raise ValueError('Embedding manifest population changed')
    for row in rows:
        row['analysis_cohort'] = cohort_by_id[row['internal_id']]
    write_csv(manifest, rows)
    write_json(args.output / 'receipt.json', {
        'code_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'freeze_sha256': sha256_file(FREEZE_PATH), 'manifest_sha256': sha256_file(manifest),
        'counts': SENSITIVITY_COUNTS, **summary,
    })


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('metadata', 'split-manifest', 'esm-dir', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    main(parser.parse_args())

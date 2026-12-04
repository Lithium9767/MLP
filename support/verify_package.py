"""Verify the D handoff inventory and optionally rerun its paired main result."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

DEFAULT_ROOT = Path(__file__).resolve().parents[1]
PAIRED_RESULTS = Path('reports/M3/spectral_hierarchy_runs/paired')


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def verify_manifest(package_root):
    manifest = package_root / 'files.sha256'
    lines = manifest.read_text(encoding='utf-8').splitlines()
    entries = dict(line.split('  ', 1)[::-1] for line in lines)
    if len(entries) != len(lines):
        raise ValueError('Duplicate manifest path')
    for name, expected in entries.items():
        path = (package_root / name).resolve()
        if not path.is_relative_to(package_root) or digest(path) != expected:
            raise ValueError(f'Package file failed verification: {name}')
    print(f'Verified {len(entries)} packaged files.')


def replay(output, package_root, source):
    output = output.resolve()
    scripts = source / 'scripts'
    expected = package_root / 'src' / PAIRED_RESULTS
    subprocess.run([
        sys.executable, str(scripts / 'm3_compare_spectral.py'),
        '--discovery', str(package_root / 'data/discovery/prepared'),
        '--validation', str(package_root / 'data/validation/prepared'),
        '--output', str(output),
    ], cwd=source, check=True)
    reference = json.loads((expected / 'summary.json').read_text(encoding='utf-8'))
    actual = json.loads((output / 'summary.json').read_text(encoding='utf-8'))
    if reference.keys() != actual.keys() or reference['methods'].keys() != actual['methods'].keys():
        raise ValueError('Unexpected replay schema')
    for key, value in reference.items():
        if key != 'methods' and actual[key] != value:
            raise ValueError(f'Replay count or label verification differs: {key}')
    for method, metrics in reference['methods'].items():
        for metric, value in metrics.items():
            if not math.isclose(value, actual['methods'][method][metric], rel_tol=0, abs_tol=1e-10):
                raise ValueError(f'Replay metric differs: {method}/{metric}')
    if read_csv(output / 'crosswalk.csv') != read_csv(expected / 'crosswalk.csv'):
        raise ValueError('Replay window crosswalk differs')
    subprocess.run([
        sys.executable, str(scripts / 'plot_m3_crosswalk.py'),
        '--crosswalk', str(output / 'crosswalk.csv'),
        '--output', str(output / 'crosswalk.png'),
    ], cwd=source, check=True)
    print('Main metrics and all crosswalk cells reproduced. Plot regenerated.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--package-root', type=Path, default=DEFAULT_ROOT,
                        help='Path to an extracted D v3 handoff')
    parser.add_argument('--source', type=Path,
                        help='Replay using a checkout instead of the archived source')
    parser.add_argument('--replay', type=Path, metavar='NEW_OUTPUT_DIR')
    args = parser.parse_args()
    package_root = args.package_root.resolve()
    verify_manifest(package_root)
    if args.replay:
        source = args.source.resolve() if args.source else package_root / 'src'
        replay(args.replay, package_root, source)

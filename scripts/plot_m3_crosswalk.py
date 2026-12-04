"""Plot validation-window overlap between K=12 and the six archived regions."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import numpy as np


REGIONS = ('α2 back', 'α2 front', 'α1–β1', 'α1 body', 'β2 back', 'β1–turn')


def main(source, output):
    with source.open(encoding='utf-8-sig', newline='') as stream:
        rows = sorted((row for row in csv.DictReader(stream) if row['split'] == 'validation'),
                      key=lambda row: int(row['cluster12']))
    if [int(row['cluster12']) for row in rows] != list(range(12)):
        raise ValueError('Expected one validation row per K12 cluster')
    counts = np.array([[int(row[f'region_{j // 2}_{j % 2}']) for j in range(6)] for row in rows])
    totals = counts.sum(axis=1)
    if (counts < 0).any() or (totals <= 0).any() or any(n != int(row['windows']) for n, row in zip(totals, rows)):
        raise ValueError('Invalid crosswalk counts')
    fractions = counts / totals[:, None]
    fig, ax = plt.subplots(figsize=(8.5, 6.2), layout='constrained')
    plot = ax.imshow(fractions, cmap='Blues', vmin=0, vmax=1, aspect='auto')
    ax.set_xticks(range(6), REGIONS)
    ax.set_yticks(range(12), [f'C{k} ({n})' for k, n in enumerate(totals)])
    ax.set_xlabel('Hierarchical six regions')
    ax.set_ylabel('Global K=12 cluster (windows)')
    ax.set_title(f'Overlap on {totals.sum():,} reserved windows')
    for (i, j), count in np.ndenumerate(counts):
        if count:
            ax.text(j, i, str(count), color='white' if fractions[i, j] >= .65 else '#202730',
                    ha='center', va='center', fontsize=9)
    fig.colorbar(plot, ax=ax, label='Fraction of each K=12 cluster')
    fig.savefig(output, dpi=180, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--crosswalk', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    main(args.crosswalk, args.output)

#!/usr/bin/env python3
"""Rebuild the CRISPRon-BE guide-level edit_fraction candidate tables.

Input is the authors' published repository (github.com/RTH-tools/crispron-BE,
data_for_model_development_V1.0). Nothing is downloaded here and nothing is
derived: the per-outcome rows are deduplicated to one row per guide, and the
only arithmetic is editingeff / 100, which converts the authors' documented
percentage to the edit_fraction scale. Any duplicate guide whose editingeff
disagrees raises instead of being averaged.

Expected output (verified 2026-12-09, repo commit c5b28d4):
  ABE  n = 22206  sha256 7364cd9c5f51ebd624fb09aee233289407ef192e4190e08b2e54198b13ff00a4
  CBE  n = 21831  sha256 36f1c7bc732591e0922a94b5df5a0139e6e49d74ef5b2991f19f04dc5db580d3
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os

SOURCE = 'sun2025:s41467-025-65200-5:crispron-BE:data_for_model_development_V1.0'
FIELDS = ['record_id', 'editor_class', 'protospacer', 'target_30nt',
          'editing_efficiency_percent', 'edit_fraction', 'total_reads',
          'edited_reads', 'dataset_source', 'partition', 'source']


def build(editor: str, data_dir: str, out_dir: str) -> str:
    seen: dict = {}
    order: list = []
    for part in ('train', 'test'):
        path = os.path.join(data_dir, f'{editor}_{part}.tsv.gz')
        with gzip.open(path, 'rt') as fh:
            for row in csv.DictReader(fh, delimiter='\t'):
                key = (row['refs'], row['surro_target'], row.get('source', ''))
                if key in seen:
                    if abs(float(seen[key]['editingeff']) - float(row['editingeff'])) > 1e-9:
                        raise ValueError(f'editingeff disagrees for guide {key}')
                    continue
                seen[key] = row
                order.append(key)

    out_path = os.path.join(out_dir, f'crispron_be_{editor.lower()}_guide_edit_fraction.csv')
    with open(out_path, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        for i, key in enumerate(order):
            row = seen[key]
            eff = float(row['editingeff'])
            writer.writerow({
                'record_id': f'crispronbe:{editor}:{i}',
                'editor_class': editor,
                'protospacer': row['refs'],
                'target_30nt': row['surro_target'],
                'editing_efficiency_percent': repr(eff),
                'edit_fraction': repr(eff / 100.0),
                'total_reads': row['total'],
                'edited_reads': row['editingCounts'],
                'dataset_source': row.get('source', ''),
                'partition': row.get('partition', ''),
                'source': SOURCE,
            })
    digest = hashlib.sha256(open(out_path, 'rb').read()).hexdigest()
    print(f'{editor}: n={len(order)} -> {out_path} sha256={digest}')
    return out_path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--crispron-be', required=True,
                    help='path to a clone of github.com/RTH-tools/crispron-BE')
    ap.add_argument('--out', required=True, help='output directory')
    args = ap.parse_args()
    data_dir = os.path.join(args.crispron_be, 'data_for_model_development_V1.0')
    os.makedirs(args.out, exist_ok=True)
    for editor in ('ABE', 'CBE'):
        build(editor, data_dir, args.out)


if __name__ == '__main__':
    main()

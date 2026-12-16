#!/usr/bin/env python3
"""Compare two runs' genotype calls (length consistency + het/hom consistency)."""
import argparse
import csv
import json
import os


def parse_call(genotype):
    if genotype is None:
        return None, 'no_call'
    g = str(genotype).strip()
    if g in ('', '.', 'NA', 'nan', 'None'):
        return None, 'no_call'
    parts = []
    for tok in g.replace(',', '/').split('/'):
        tok = tok.strip()
        if not tok or tok == '.':
            return None, 'no_call'
        try:
            v = float(tok)
        except ValueError:
            return None, 'no_call'
        parts.append(int(round(v)) if abs(v - round(v)) < 1e-6 else v)
    alleles = tuple(sorted(parts))
    zyg = 'het' if len(set(alleles)) > 1 else 'hom'
    return alleles, zyg


def load_calls(path):
    out = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            out[(row['sample'], row['primer'])] = parse_call(row['genotype'])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--calls1', required=True)
    ap.add_argument('--calls2', required=True)
    ap.add_argument('--loci', default='', help='optional TSV with sample, primer columns')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--run1', default='run1')
    ap.add_argument('--run2', default='run2')
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    c1 = load_calls(args.calls1)
    c2 = load_calls(args.calls2)
    if args.loci:
        with open(args.loci) as f:
            loci = [(r['sample'], r['primer']) for r in csv.DictReader(f, delimiter='\t')]
    else:
        loci = sorted(set(c1) & set(c2))
    rows = []
    stats = {'n_loci': len(loci), 'called_run1': 0, 'called_run2': 0,
             'both_called': 0, 'length_consistent': 0, 'het_hom_consistent': 0,
             'both_no_call': 0}
    for key in loci:
        a1, z1 = c1.get(key, (None, 'no_call'))
        a2, z2 = c2.get(key, (None, 'no_call'))
        if a1 is not None:
            stats['called_run1'] += 1
        if a2 is not None:
            stats['called_run2'] += 1
        if a1 is None and a2 is None:
            stats['both_no_call'] += 1
        lc = a1 is not None and a2 is not None and a1 == a2
        zc = a1 is not None and a2 is not None and z1 == z2
        if a1 is not None and a2 is not None:
            stats['both_called'] += 1
        if lc:
            stats['length_consistent'] += 1
        if zc:
            stats['het_hom_consistent'] += 1
        rows.append([key[0], key[1],
                     '/'.join(map(str, a1)) if a1 else '.',
                     '/'.join(map(str, a2)) if a2 else '.',
                     z1, z2, 'yes' if lc else 'no', 'yes' if zc else 'no'])
    n = len(loci) or 1
    stats['length_consistency_ratio'] = stats['length_consistent'] / n
    stats['het_hom_consistency_ratio'] = stats['het_hom_consistent'] / n
    stats['call_rate_run1'] = stats['called_run1'] / n
    stats['call_rate_run2'] = stats['called_run2'] / n

    with open(os.path.join(args.out_dir, 'consistency.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'primer', 'gt_run1', 'gt_run2',
                    'zyg_run1', 'zyg_run2', 'length_consistent', 'het_hom_consistent'])
        w.writerows(rows)
    with open(os.path.join(args.out_dir, 'summary.json'), 'w') as f:
        json.dump(stats, f, indent=2)
    print(json.dumps(stats, indent=2))


if __name__ == '__main__':
    main()

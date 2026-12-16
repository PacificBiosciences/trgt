#!/usr/bin/env python3
"""Stage 1: deterministic per-run template selection.

For each locus, keep exact read sequences with count >= max(5, 0.15 * max_count),
choose the longest, and break length ties lexicographically.  Only reads from
the current run are used.
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_fastq_seqs, read_primer_names, read_sample_sheet, count_exact


def pick_template(seqs, frac=0.15, min_count=5):
    u = count_exact(seqs)
    if not u:
        return None
    maxc = max(u.values())
    thr = max(min_count, frac * maxc)
    cands = [(s, c) for s, c in u.items() if c >= thr]
    if not cands:
        # Low-depth fallback (never reached for >=5-read loci): most frequent
        # sequence, tie broken by longer length then lexicographic order.
        mc = max(u.values())
        cands = [(s, c) for s, c in u.items() if c == mc]
        cands.sort(key=lambda sc: (-sc[1], -len(sc[0]), sc[0]))
        return cands[0]
    cands.sort(key=lambda sc: (-len(sc[0]), sc[0]))
    return cands[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--amplicut-dir', required=True)
    ap.add_argument('--sample-sheet', required=True)
    ap.add_argument('--run', required=True)
    ap.add_argument('--primers', required=True)
    ap.add_argument('--out-fa', required=True)
    ap.add_argument('--frac', type=float, default=0.15)
    ap.add_argument('--min-count', type=int, default=5)
    args = ap.parse_args()

    primers = read_primer_names(args.primers)
    sheet = read_sample_sheet(args.sample_sheet, [args.run])
    n = 0
    with open(args.out_fa, 'w') as f:
        for sample, bc in sheet:
            bc_name = bc[args.run]
            for primer in primers:
                fastq = os.path.join(args.amplicut_dir, f'{bc_name}__{primer}.fastq')
                seqs = read_fastq_seqs(fastq)
                if not seqs:
                    continue
                picked = pick_template(seqs, args.frac, args.min_count)
                if picked is None:
                    continue
                seq, _ = picked
                f.write(f'>{sample}__{primer}\n{seq}\n')
                n += 1
    print(f'wrote {n} templates -> {args.out_fa}')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Stage 3: anchor-based per-SSR-region read length measurement.

Each SSR region is flanked by two anchors placed `pad` bp outside the region
(default 6 bp, anchor length 24 bp).  Anchors are located independently in each
read with edlib semi-global approximate matching (k ~= 25% of anchor length),
and the region length is the compensated distance between the matched anchors.
This avoids global-alignment gap-placement ambiguity inside repeats and records
per-read joint vectors across all regions for multi-region phasing.
"""
import argparse
import collections
import csv
import json
import os
import pickle
import re
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_fastq_seqs, read_primer_names, read_sample_sheet
import edlib

GFF_NOTE_RE = re.compile(r"Note=\(([ACGT]+)\)(\d+)")


def parse_gff(gff, minlen):
    raw = {}
    with open(gff) as f:
        for line in f:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9:
                continue
            m = GFF_NOTE_RE.search(c[8])
            if not m:
                continue
            motif, reps = m.group(1), int(m.group(2))
            if reps * len(motif) < minlen:
                continue
            key = tuple(c[0].rsplit('__', 1))
            raw.setdefault(key, []).append({
                'start': int(c[3]) - 1, 'end': int(c[4]),
                'unit': len(motif), 'reps': reps, 'motif': motif})
    return raw


def find_best(anchor, read, k, expected=None):
    r = edlib.align(anchor, read, mode='HW', task='locations', k=k)
    d = r['editDistance']
    if d < 0 or not r.get('locations'):
        return None
    locs = [(s, e + 1) for s, e in r['locations']]
    if len(locs) == 1 or expected is None:
        return (locs[0][0], locs[0][1], d)
    best = min(locs, key=lambda se: abs(se[0] - expected))
    return (best[0], best[1], d)


def build_region_specs(template, patterns, merge_gap=12, anchor_len=24,
                       min_anchor=8, min_ssr_len=6, pad=6):
    hits = [h for h in patterns if (h['end'] - h['start']) >= min_ssr_len]
    if not hits:
        return []
    hs = sorted(hits, key=lambda r: (r['start'], -r['end'], r['unit']))
    groups = []
    cur = [hs[0]]
    cur_e = hs[0]['end']
    for r in hs[1:]:
        if r['start'] <= cur_e + merge_gap:
            cur.append(r)
            cur_e = max(cur_e, r['end'])
        else:
            groups.append(cur)
            cur = [r]
            cur_e = r['end']
    groups.append(cur)
    regions = []
    for g in groups:
        s = min(r['start'] for r in g)
        e = max(r['end'] for r in g)
        motifs = []
        seen = set()
        for r in sorted(g, key=lambda r: (r['start'], r['unit'], -r['reps'])):
            tok = f"{r['motif']}x{r['reps']}"
            if tok not in seen:
                seen.add(tok)
                motifs.append(tok)
        regions.append({
            'start': s, 'end': e, 'span': e - s,
            'motifs': ';'.join(motifs),
            'unit': min(r['unit'] for r in g), 'hits': g})
    T = len(template)
    specs = []
    for j, rg in enumerate(regions):
        prev_e = regions[j - 1]['end'] if j > 0 else 0
        next_s = regions[j + 1]['start'] if j + 1 < len(regions) else T
        avail_l = rg['start'] - prev_e
        avail_r = next_s - rg['end']
        pad_l = min(pad, max(0, avail_l - min_anchor))
        pad_r = min(pad, max(0, avail_r - min_anchor))
        l_end_t = rg['start'] - pad_l
        l_start_t = max(prev_e, l_end_t - anchor_len)
        r_start_t = rg['end'] + pad_r
        r_end_t = min(next_s, r_start_t + anchor_len)
        la = template[l_start_t:l_end_t]
        ra = template[r_start_t:r_end_t]
        mode_l = 'anchor' if len(la) >= min_anchor else None
        mode_r = 'anchor' if len(ra) >= min_anchor else None
        if mode_l is None and l_start_t <= 1 and l_end_t > 0:
            mode_l = 'prefix'
        if mode_r is None and r_end_t >= T - 1 and T - r_start_t > 0:
            mode_r = 'suffix'
        if mode_l is None or mode_r is None:
            continue
        specs.append({**rg, 'idx': len(specs),
                      'left_anchor': la, 'right_anchor': ra,
                      'left_mode': mode_l, 'right_mode': mode_r,
                      'pad_l': pad_l, 'pad_r': pad_r,
                      'l_start_t': l_start_t, 'r_start_t': r_start_t})
    return specs


def measure_locus(fastq, sample, primer, template, patterns, cfg):
    seqs = read_fastq_seqs(fastq)
    out = {'sample': sample, 'primer': primer, 'n_reads': len(seqs),
           'template_len': len(template) if template else 0, 'regions': [],
           'raw_len_counts': dict(collections.Counter(len(s) for s in seqs))}
    if not seqs or not template:
        return out
    specs = build_region_specs(template, patterns, cfg['merge_gap'],
                               cfg['anchor_len'], cfg['min_anchor'],
                               cfg['min_ssr_len'], cfg['pad'])
    if not specs:
        return out
    T = len(template)
    for rg in specs:
        la, ra = rg['left_anchor'], rg['right_anchor']
        rg['k_left'] = max(1, int(round(0.25 * len(la)))) if rg['left_mode'] == 'anchor' else 0
        rg['k_right'] = max(1, int(round(0.25 * len(ra)))) if rg['right_mode'] == 'anchor' else 0
        rg['counts_adj'] = collections.Counter()
        rg['counts_ext'] = collections.Counter()
        rg['counts_raw'] = collections.Counter()
        rg['counts'] = collections.Counter()
        rg['n_missing'] = 0
    active = specs
    vec_counts = collections.Counter()
    for sq in seqs:
        vals = []
        ok_all = True
        for rg in active:
            la, ra = rg['left_anchor'], rg['right_anchor']
            if rg['left_mode'] == 'anchor':
                lm = find_best(la, sq, rg['k_left'], expected=rg['l_start_t'])
                if lm is None:
                    rg['n_missing'] += 1
                    vals.append(None)
                    ok_all = False
                    continue
                L = lm[1] + rg['pad_l']
            else:
                L = rg['start']
                if len(sq) < L:
                    rg['n_missing'] += 1
                    vals.append(None)
                    ok_all = False
                    continue
            if rg['right_mode'] == 'anchor':
                expected_r = len(sq) - (T - rg['r_start_t'])
                rm = find_best(ra, sq, rg['k_right'], expected=expected_r)
                if rm is None:
                    rg['n_missing'] += 1
                    vals.append(None)
                    ok_all = False
                    continue
                R = rm[0] - rg['pad_r']
            else:
                R = len(sq) - (T - rg['end'])
            A = R - L + rg['pad_l'] + rg['pad_r']
            d = R - L
            if d < -60 or d > 3 * T + 300:
                rg['n_missing'] += 1
                vals.append(None)
                ok_all = False
                continue
            rg['counts_raw'][d] += 1
            rg['counts_ext'][max(0, A)] += 1
            adj = max(0, d)
            rg['counts_adj'][adj] += 1
            rg['counts'][adj] += 1
            vals.append(adj)
        if len(active) > 1 and ok_all:
            vec_counts[tuple(vals)] += 1
    out['regions'] = specs
    out['vec_counts'] = dict(vec_counts)
    return out


def load_fasta(path):
    tmpl = {}
    name = None
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                name = line[1:].strip()
                tmpl[name] = ''
            else:
                tmpl[name] += line.strip()
    return tmpl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--amplicut-dir', required=True)
    ap.add_argument('--sample-sheet', required=True)
    ap.add_argument('--run', required=True)
    ap.add_argument('--primers', required=True)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--fa', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--merge-gap', type=int, default=12)
    ap.add_argument('--anchor-len', type=int, default=24)
    ap.add_argument('--min-anchor', type=int, default=8)
    ap.add_argument('--min-ssr-len', type=int, default=6)
    ap.add_argument('--pad', type=int, default=6)
    ap.add_argument('--procs', type=int, default=1)
    args = ap.parse_args()

    tmpl = load_fasta(args.fa)
    patterns = parse_gff(args.gff, args.min_ssr_len)
    primers = read_primer_names(args.primers)
    sheet = read_sample_sheet(args.sample_sheet, [args.run])
    cfg = {'merge_gap': args.merge_gap, 'anchor_len': args.anchor_len,
           'min_anchor': args.min_anchor, 'min_ssr_len': args.min_ssr_len,
           'pad': args.pad}
    tasks = []
    for sample, bc in sheet:
        bc_name = bc[args.run]
        for primer in primers:
            key = f'{sample}__{primer}'
            fastq = os.path.join(args.amplicut_dir, f'{bc_name}__{primer}.fastq')
            tasks.append((fastq, sample, primer, tmpl.get(key), patterns.get((sample, primer), []), cfg))
    if args.procs > 1 and len(tasks) > 1:
        with Pool(args.procs) as pool:
            results = pool.starmap(measure_locus, tasks, chunksize=4)
    else:
        results = [measure_locus(*t) for t in tasks]
    cache = {(r['sample'], r['primer']): r for r in results}
    with open(args.out, 'wb') as f:
        pickle.dump(cache, f)
    print(f'wrote {args.out}: loci={len(cache)} reads={sum(r["n_reads"] for r in results)} '
          f'regions={sum(len(r["regions"]) for r in results)}')


if __name__ == '__main__':
    main()

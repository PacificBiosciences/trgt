#!/usr/bin/env python3
"""Stage 4: SSR-region panel-kernel mixture model genotyping.

Fixed strategy: combined_best SSR-region (task-compliant SSR-region bp).

Per region:
  hom: P(l) = K(l - a)
  het: P(l) = w K(l - a) + (1-w) K(l - b), w fitted by EM
  K = copy-interpolated, tempered (0.8), floored (1e-4) reference-panel kernel
Decision:
  LR = 2*(LL_het - LL_hom) >= 30
  dlln = LR/(2n) >= 0.5 (>= 0.4 for adjacent alleles |a-b| <= unit)
  minor_frac >= 0.15 (>= 0.40 for adjacent alleles)
  minor reads >= 10
Multi-region: per-region calls phased with read-level joint vectors; allele
lengths are summed over regions per haplotype.
"""
import argparse
import collections
import csv
import math
import os
import pickle
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kernel import GenericBank, MAXD, EPS
from common import read_primer_names, read_sample_sheet

FIXED_OPTS = {
    'source': 'adj',
    'grid': 'auto',
    'auto_grid_frac': 0.75,
    'cand_mode': 'support',
    'cand_min_frac': 0.05,
    'lr_thresh': 30.0,
    'dlln_thresh': 0.5,
    'min_minor': 0.15,
    'adj_minor': 0.40,
    'min_minor_reads': 10,
    'fixed_w': None,
    'em_iter': 25,
    'phase_conf': 5.0,
    'pair_min_gap': 1,
    'dlln_adj': 0.40,
    'max_width': 100,
}

FIXED_KERNEL = {
    'sigma': 2.5,
    'temper': 0.8,
    'floor': 1e-4,
}


def trim_outliers(counts, max_keep_width=120):
    if not counts:
        return {}
    items = sorted(counts.items())
    tot = sum(counts.values())
    acc = 0
    med = items[0][0]
    for l, c in items:
        acc += c
        if acc >= tot / 2:
            med = l
            break
    out = {l: c for l, c in counts.items() if abs(l - med) <= max_keep_width}
    return out if out else dict(counts)


def call_region(counts, unit, span, bank, opts):
    counts = trim_outliers(counts)
    if not counts:
        return {'alleles': None, 'zygosity': 'no_call', 'n': 0}
    obs = np.array(sorted(counts), dtype=np.float64)
    cnt = np.array([counts[int(l)] for l in obs], dtype=np.float64)
    n = cnt.sum()
    min_l, max_l = int(obs.min()), int(obs.max())

    grid_mode = opts['grid']
    grid_unit = grid_mode == 'unit' and unit > 0
    if grid_mode == 'auto' and unit > 0:
        base0 = span % unit
        ongrid = sum(c for l, c in zip(obs, cnt) if (int(round(l)) - base0) % unit == 0)
        grid_unit = (ongrid / n) >= opts.get('auto_grid_frac', 0.75)
    if grid_unit:
        base = span % unit
        all_cands = [a for a in range(min_l - 1, max_l + 2) if a % unit == base]
        if not all_cands:
            all_cands = list(range(min_l, max_l + 1))
        support = collections.Counter()
        for l, c in zip(obs, cnt):
            a = int(round((l - base) / unit)) * unit + base
            support[a] += int(c)
        cands = all_cands
    else:
        all_cands = (list(range(min_l, max_l + 1))
                     if max_l - min_l <= opts.get('max_width', 100)
                     else sorted(set(int(l) for l in obs)))
        support = collections.Counter({int(l): int(c) for l, c in zip(obs, cnt)})
        cands = all_cands

    cmode = opts.get('cand_mode', 'range')
    if cmode == 'topk':
        K = opts.get('cand_k', 6)
        cands = [a for a, _ in sorted(support.items(), key=lambda kv: (-kv[1], kv[0]))[:K]]
        if len(cands) < 1:
            cands = all_cands
        cands = [a for a in all_cands if a in set(cands)] or sorted(cands)
    elif cmode == 'support':
        frac = opts.get('cand_min_frac', 0.03)
        cands = [a for a in all_cands if support.get(a, 0) >= max(2, frac * n)]
        if len(cands) < 1:
            cands = all_cands
    elif cmode == 'peaks':
        sc = sorted(support.items())
        cands = []
        for a in all_cands:
            v = support.get(a, 0)
            if v <= 0:
                continue
            left = support.get(a - unit, 0) if grid_unit else support.get(a - 1, 0)
            right = support.get(a + unit, 0) if grid_unit else support.get(a + 1, 0)
            if v >= left and v >= right:
                cands.append(a)
        top = [a for a, _ in sorted(support.items(), key=lambda kv: (-kv[1], kv[0]))[:opts.get('cand_k', 4)]]
        cands = sorted(set(cands) | set(a for a in top if a in set(all_cands)))
        if not cands:
            cands = all_cands

    alleles = np.array(cands, dtype=np.float64)
    logP = bank.kernel_matrix(unit, obs, alleles)
    hom_ll = cnt @ logP
    ibest_hom = int(np.argmax(hom_ll))
    best_hom_ll = float(hom_ll[ibest_hom])
    best_hom_a = int(alleles[ibest_hom])
    C = len(alleles)
    ii, jj = np.triu_indices(C, k=opts.get('pair_min_gap', 1))
    if len(ii) == 0:
        return {'alleles': [best_hom_a], 'zygosity': 'hom', 'n': int(n),
                'hom_ll': best_hom_ll, 'lr': 0.0, 'minor_frac': 0.0,
                'minor_reads': 0.0, 'resp': {}, 'best_hom': best_hom_a,
                'best_het': [best_hom_a, best_hom_a], 'w': 0.0, 'het_ll': best_hom_ll}

    logPi = logP[:, ii]
    logPj = logP[:, jj]
    P = len(ii)
    c2 = cnt[:, None]
    w = np.full(P, 0.5, dtype=np.float64)
    for _ in range(opts.get('em_iter', 25)):
        logw = np.log(w)
        log1w = np.log1p(-w)
        lm = np.logaddexp(logw[None, :] + logPi, log1w[None, :] + logPj)
        r = np.exp(logw[None, :] + logPi - lm)
        w_new = np.clip((c2 * r).sum(axis=0) / n, 0.01, 0.99)
        if np.max(np.abs(w_new - w)) < 1e-5:
            w = w_new
            break
        w = w_new
    logw = np.log(w)
    log1w = np.log1p(-w)
    lm = np.logaddexp(logw[None, :] + logPi, log1w[None, :] + logPj)
    LL = (c2 * lm).sum(axis=0)
    ip = int(np.argmax(LL))
    best_het_ll = float(LL[ip])
    a_idx, b_idx = int(ii[ip]), int(jj[ip])
    a_val, b_val = int(alleles[a_idx]), int(alleles[b_idx])
    wb = float(w[ip])
    if opts.get('fixed_w') is not None:
        fw = float(opts['fixed_w'])
        lmA = np.logaddexp(math.log(fw) + logP[:, a_idx],
                           math.log(1 - fw) + logP[:, b_idx])
        best_het_ll = float((cnt * lmA).sum())
        wb = fw
    else:
        lmA = np.logaddexp(math.log(max(wb, 1e-12)) + logP[:, a_idx],
                           math.log(max(1 - wb, 1e-12)) + logP[:, b_idx])
    resp_a = np.exp(math.log(max(wb, 1e-12)) + logP[:, a_idx] - lmA)
    mass_a = float((cnt * resp_a).sum() / n)
    minor_frac = min(mass_a, 1 - mass_a) if opts.get('fixed_w') is not None else min(wb, 1 - wb)
    minor_reads = n * minor_frac
    lr = 2.0 * (best_het_ll - best_hom_ll)
    diff = abs(a_val - b_val)
    is_adjacent = (diff <= unit)
    minor_req = opts['min_minor']
    if is_adjacent:
        minor_req = max(minor_req, opts.get('adj_minor', 0.0))
    het = (lr >= opts['lr_thresh'] and minor_frac >= minor_req
           and minor_reads >= opts['min_minor_reads'] and a_val != b_val)
    dthr = opts.get('dlln_thresh')
    if dthr is not None:
        if is_adjacent and opts.get('dlln_adj') is not None:
            dthr = opts['dlln_adj']
        het = het and (lr / (2.0 * n) >= dthr)

    resp = {}
    if het:
        la = logP[:, a_idx] + math.log(max(wb, 1e-12))
        lb = logP[:, b_idx] + math.log(max(1 - wb, 1e-12))
        dd = la - lb
        for k, l in enumerate(obs):
            if abs(dd[k]) >= math.log(opts['phase_conf']):
                resp[int(l)] = 0 if dd[k] > 0 else 1
        alleles_out = sorted([a_val, b_val])
        zyg = 'het'
    else:
        alleles_out = [best_hom_a]
        zyg = 'hom'
    return {'alleles': alleles_out, 'zygosity': zyg, 'n': int(n),
            'hom_ll': best_hom_ll, 'het_ll': best_het_ll, 'lr': lr,
            'minor_frac': minor_frac, 'minor_reads': minor_reads,
            'best_hom': best_hom_a, 'best_het': [a_val, b_val], 'w': wb,
            'resp': resp, 'cand_range': [int(alleles[0]), int(alleles[-1])]}


def merge_regions(region_calls, vec_counts, opts):
    if not region_calls:
        return {'genotype': '.', 'zygosity': 'no_call', 'alleles': None,
                'region_summary': '', 'phase_support': 0}
    called = [(j, rc) for j, rc in enumerate(region_calls) if rc['alleles'] is not None]
    if not called:
        return {'genotype': '.', 'zygosity': 'no_call', 'alleles': None,
                'region_summary': '', 'phase_support': 0}
    het_pos = [(j, rc) for j, rc in called if len(rc['alleles']) > 1]
    base_sum = sum(rc['alleles'][0] for j, rc in called if len(rc['alleles']) == 1)
    summary = ';'.join(f"R{j}:{'/'.join(map(str, rc['alleles']))}:{rc['zygosity']}"
                       for j, rc in called)
    if not het_pos:
        a = base_sum
        return {'genotype': str(a), 'zygosity': 'hom', 'alleles': [a],
                'region_summary': summary, 'phase_support': 0}
    k = len(het_pos)
    combo = collections.Counter()
    total_vec = sum(vec_counts.values())
    for vec, c in vec_counts.items():
        if len(vec) != len(region_calls):
            continue
        roles = []
        ok = True
        for j, rc in het_pos:
            v = vec[j]
            if v is None:
                ok = False
                break
            r = rc.get('resp', {}).get(v)
            if r is None:
                al = sorted(rc['alleles'])
                if v == al[0]:
                    r = 0
                elif v == al[1]:
                    r = 1
                else:
                    ok = False
                    break
            roles.append(r)
        if ok:
            combo[tuple(roles)] += c
    best_score = -1
    best_assign = None
    for mask in range(1 << (k - 1)) if k > 1 else [0]:
        r1 = [0] + [((mask >> (t - 1)) & 1) for t in range(1, k)]
        r2 = [1 - x for x in r1]
        score = combo.get(tuple(r1), 0) + combo.get(tuple(r2), 0)
        if score > best_score:
            best_score = score
            best_assign = (r1, r2)
    r1, r2 = best_assign

    def haplotype_sum(rr):
        s = base_sum
        for idx, (j, rc) in enumerate(het_pos):
            al = sorted(rc['alleles'])
            s += al[rr[idx]]
        return s

    s1, s2 = sorted([haplotype_sum(r1), haplotype_sum(r2)])
    alleles = [s1] if s1 == s2 else [s1, s2]
    zyg = 'het' if len(alleles) == 2 else 'hom'
    gt = '/'.join(map(str, alleles))
    return {'genotype': gt, 'zygosity': zyg, 'alleles': alleles,
            'region_summary': summary, 'phase_support': best_score,
            'phase_support_frac': best_score / total_vec if total_vec else 0.0}


def genotype_locus(rec, bank, opts):
    regions = rec.get('regions', [])
    region_calls = []
    for rg in regions:
        key = {'adj': 'counts_adj', 'ext': 'counts_ext'}.get(opts.get('source', 'adj'), 'counts')
        counts = rg.get(key, {})
        unit = rg.get('unit', 3)
        span = rg.get('span', max(counts) if counts else 0)
        rc = call_region(counts, unit, span, bank, opts)
        rc['region_idx'] = rg['idx']
        rc['motifs'] = rg['motifs']
        rc['unit'] = unit
        region_calls.append(rc)
    if not regions:
        counts = rec.get('raw_len_counts', {})
        if not counts:
            return {'genotype': '.', 'zygosity': 'no_call', 'alleles': None,
                    'region_summary': 'NO_SSR(whole):.', 'phase_support': 0,
                    'region_calls': []}
        med = sorted(counts.items())
        tot = sum(counts.values())
        acc = 0
        medlen = med[0][0]
        for l, c in med:
            acc += c
            if acc >= tot / 2:
                medlen = l
                break
        rc = call_region(counts, 3, int(medlen), bank, opts)
        if rc['alleles'] is None:
            return {'genotype': '.', 'zygosity': 'no_call', 'alleles': None,
                    'region_summary': 'NO_SSR(whole):.', 'phase_support': 0,
                    'region_calls': [rc]}
        alleles = rc['alleles']
        return {'genotype': '/'.join(map(str, alleles)),
                'zygosity': rc['zygosity'], 'alleles': alleles,
                'region_summary': f"NO_SSR(whole):{'/'.join(map(str, alleles))}:{rc['zygosity']}",
                'phase_support': 0, 'region_calls': [rc]}
    merged = merge_regions(region_calls, rec.get('vec_counts', {}), opts)
    merged['region_calls'] = region_calls
    return merged


def run_genotype(cache, bank, opts):
    out = {}
    for key, rec in cache.items():
        out[key] = genotype_locus(rec, bank, opts)
    return out


def write_calls(path, calls, cache):
    cols = ['sample', 'primer', 'genotype', 'zygosity', 'coordinate',
            'n_reads', 'n_regions', 'template_len', 'phase_support',
            'region_summary']
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for key in sorted(calls):
            c = calls[key]
            rec = cache.get(key, {})
            w.writerow([
                key[0], key[1], c['genotype'], c['zygosity'], 'ssr_region',
                rec.get('n_reads', 0), len(rec.get('regions', [])),
                rec.get('template_len', ''), c.get('phase_support', 0),
                c.get('region_summary', ''),
            ])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--measure', required=True, help='measurement pickle for one run')
    ap.add_argument('--panel-error-model', required=True)
    ap.add_argument('--panel-stats', default='')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    cache = pickle.load(open(args.measure, 'rb'))
    bank = GenericBank(args.panel_error_model, args.panel_stats or None,
                       sigma=FIXED_KERNEL['sigma'],
                       temper=FIXED_KERNEL['temper'],
                       floor=FIXED_KERNEL['floor'])
    calls = run_genotype(cache, bank, FIXED_OPTS)
    write_calls(args.out, calls, cache)
    print(f'wrote {args.out}: loci={len(calls)}')


if __name__ == '__main__':
    main()

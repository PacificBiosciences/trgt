"""Reference-panel empirical error kernels for SSR-region genotyping.

The kernel K(delta | unit, copy) is estimated from real-reference panel data
(unit_copy_delta_distribution.tsv).  Copy numbers are interpolated across the
panel with a Gaussian weight, the kernel is tempered and floored to avoid
zero-probability tails, then renormalised.
"""
import csv
import collections
import math
import os
import numpy as np

MAXD = 80
EPS = 1e-7


class KernelBank:
    def __init__(self, delta_tsv, stats_tsv):
        self.delta_tsv = delta_tsv
        self.stats_tsv = stats_tsv
        self.logk = {}
        self.copies = collections.defaultdict(list)
        rows = list(csv.DictReader(open(delta_tsv), delimiter='\t'))
        stats = {}
        if stats_tsv and os.path.exists(stats_tsv):
            for r in csv.DictReader(open(stats_tsv), delimiter='\t'):
                stats[(int(r['unit']), int(r['copy_number']))] = int(r['n_reads'])
        dist = collections.defaultdict(dict)
        for r in rows:
            u = int(r['unit'])
            c = int(r['copy_number'])
            d = int(r['delta'])
            if -MAXD <= d <= MAXD:
                dist[(u, c)][d] = dist[(u, c)].get(d, 0.0) + float(r['fraction'])
        for (u, c) in dist:
            self.copies[u].append(c)
        for u in self.copies:
            self.copies[u].sort()
        for key, dd in dist.items():
            arr = np.full(2 * MAXD + 1, EPS, dtype=np.float64)
            for d, p in dd.items():
                arr[d + MAXD] += p
            arr /= arr.sum()
            self.logk[key] = np.log(arr)
        self.units = sorted(self.copies.keys())

    def nearest_copy(self, unit, copy):
        if unit not in self.copies:
            unit = min(self.units, key=lambda u: abs(u - unit))
        cs = self.copies[unit]
        return min(cs, key=lambda c: abs(c - copy))

    def smooth_panel_logk(self, unit, copy, sigma=2.5):
        if unit not in self.copies:
            unit = min(self.units, key=lambda u: abs(u - unit))
        cs = self.copies[unit]
        qcopy = min(max(copy, cs[0]), cs[-1])
        ws = [math.exp(-0.5 * ((qcopy - c) / sigma) ** 2) for c in cs]
        tot = sum(ws)
        if tot <= 0:
            ws = [1.0 if c == min(cs, key=lambda x: abs(qcopy - x)) else 0.0 for c in cs]
            tot = sum(ws)
        arr = np.zeros(2 * MAXD + 1, dtype=np.float64)
        for c, w in zip(cs, ws):
            arr += (w / tot) * np.exp(self.logk[(unit, c)])
        arr = arr + EPS
        arr /= arr.sum()
        return np.log(arr)



class GenericBank:
    """Tempered/floored panel kernel with copy interpolation (SSR-region model)."""

    def __init__(self, delta_tsv, stats_tsv=None, sigma=2.5, temper=0.8, floor=1e-4):
        self.kb = KernelBank(delta_tsv, stats_tsv)
        self.sigma = sigma
        self.temper = temper
        self.floor = floor
        self.cache = {}

    def logk_for(self, unit, allele_len):
        key = ('smooth', unit, allele_len, self.sigma)
        if key not in self.cache:
            copy = max(3, int(round(allele_len / max(unit, 1))))
            lk = self.kb.smooth_panel_logk(unit, copy, sigma=self.sigma)
            arr = np.exp(lk) ** self.temper
            arr = arr + self.floor
            arr = arr / arr.sum()
            self.cache[key] = np.log(arr)
        return self.cache[key]

    def kernel_matrix(self, unit, obs_lens, alleles):
        M = np.empty((len(obs_lens), len(alleles)), dtype=float)
        for j, a in enumerate(alleles):
            logk = self.logk_for(unit, a)
            d = np.rint(obs_lens - a).astype(int)
            ok = (d >= -MAXD) & (d <= MAXD)
            col = np.full(len(obs_lens), math.log(EPS))
            col[ok] = logk[d[ok] + MAXD]
            M[:, j] = col
        return M

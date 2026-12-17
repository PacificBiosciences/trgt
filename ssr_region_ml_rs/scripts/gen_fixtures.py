#!/usr/bin/env python3
"""Development-time generator for golden fixtures in tests/fixtures/.

Runs the frozen Python baseline (`pipeline/ssr_region_ml/scripts`) on fixed
inputs and writes JSON/TSV fixtures. Not used at runtime and not required by
the Rust tests (fixtures are committed).
"""
import collections
import csv
import json
import os
import pickle
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
PY = os.path.join(ROOT, 'pipeline', 'ssr_region_ml', 'scripts')
RUN = os.path.join(ROOT, 'runs', 'job08_corn_genotyping_v4_ssr_region_ml')
PANEL = os.path.join(ROOT, 'runs', 'job8_amplicon_reference_panel', 'results')
FIX = os.path.abspath(os.path.join(HERE, '..', 'tests', 'fixtures'))
sys.path.insert(0, PY)

import measure
import templates
import kernel
import genotype

os.makedirs(FIX, exist_ok=True)


def dump(name, obj):
    path = os.path.join(FIX, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write('\n')
    print('wrote', path, os.path.getsize(path))


def map_to_pairs(m):
    return [[int(k), int(v)] for k, v in sorted(m.items())]


def spec_to_json(s):
    return {
        'idx': s['idx'], 'start': s['start'], 'end': s['end'], 'span': s['span'],
        'motifs': s['motifs'], 'unit': s['unit'],
        'left_anchor': s['left_anchor'], 'right_anchor': s['right_anchor'],
        'left_mode': s['left_mode'], 'right_mode': s['right_mode'],
        'pad_l': s['pad_l'], 'pad_r': s['pad_r'],
        'l_start_t': s['l_start_t'], 'r_start_t': s['r_start_t'],
    }


def region_meas_to_json(rg):
    return {
        'spec': spec_to_json(rg),
        'k_left': rg['k_left'], 'k_right': rg['k_right'],
        'counts_adj': map_to_pairs(rg['counts_adj']),
        'counts_ext': map_to_pairs(rg['counts_ext']),
        'counts_raw': map_to_pairs(rg['counts_raw']),
        'counts': map_to_pairs(rg['counts']),
        'n_missing': rg['n_missing'],
    }


def vec_counts_to_json(vc):
    return [{'vec': [int(x) for x in v], 'count': int(c)}
            for v, c in sorted((tuple(v), c) for v, c in vc.items())]


def rec_to_json(rec):
    return {
        'barcode': rec.get('sample', rec.get('barcode', '')),
        'primer': rec['primer'],
        'n_reads': rec['n_reads'],
        'template_len': rec['template_len'],
        'raw_len_counts': [[int(k), int(v)] for k, v in sorted(rec['raw_len_counts'].items())],
        'regions': [region_meas_to_json(r) for r in rec.get('regions', [])],
        'vec_counts': vec_counts_to_json(rec.get('vec_counts', {})),
    }


# ---------------------------------------------------------------- templates
tpl_cases = []
seqsets = [
    ([], None),
    (['A', 'A', 'C'], None),
    (['ACGTACGT'] * 10 + ['ACGTACGTAA'] * 8, None),
    (['AAAA', 'AAAA', 'CCCCCC'], None),  # low-depth fallback: most frequent
    (['AA', 'AA', 'AAAA'], None),        # fallback tie count -> longest
    (['GG', 'GG', 'CC'], None),          # fallback tie count+len -> lex
    (['ACGTACGTAAAA'] * 5 + ['ACGTACGT'] * 4, None),
    (['ACGTACGTAAAA'] * 2 + ['ACGTACGT'] * 4, {'frac': 0.5, 'min_count': 1}),
]
for seqs, params in seqsets:
    p = {'frac': 0.15, 'min_count': 5}
    if params:
        p.update(params)
    picked = templates.pick_template(seqs, p['frac'], p['min_count'])
    tpl_cases.append({'seqs': seqs, 'params': p,
                      'expected': None if picked is None else picked[0]})
dump('templates_cases.json', tpl_cases)

# ---------------------------------------------------------------------- ssr
fa_path = os.path.join(RUN, 'work', 'templates_20261208_Run0001.fa')
gff_path = os.path.join(RUN, 'work', 'templates_20261208_Run0001.gff')
tmpl = measure.load_fasta(fa_path)
gff = measure.parse_gff(gff_path, 1)
ssr_cases = []


def add_ssr(name, seq, hits):
    ssr_cases.append({'name': name, 'template': seq,
                      'hits': sorted([
                          {'start': int(h[0]), 'end': int(h[1]), 'motif': h[2],
                           'unit': len(h[2]), 'reps': int(h[3])} for h in hits],
                          key=lambda h: (h['start'], h['end'], h['motif']))})

add_ssr('synthetic_gaaa', 'GAAAGAAAGAAAGAAA', [(0, 16, 'GAAA', 4)])
add_ssr('synthetic_tatat', 'TATATATATATAT', [(0, 12, 'TA', 6)])
add_ssr('synthetic_acgt', 'ACGTACGTACGTACGTACGT', [(0, 20, 'ACGT', 5)])
add_ssr('synthetic_abutting', 'A' * 6 + 'C' * 10 + 'T' * 5, [])
add_ssr('synthetic_homopolymer_only', 'T' * 12, [])
# Real templates chosen for hit variety.
real_with_hits = []
for key, seq in tmpl.items():
    hits = gff.get(tuple(key.rsplit('__', 1)), [])
    if hits:
        real_with_hits.append((key, seq, hits))
# pick first 12 distinct loci + ones with suffix/more regions
picked = [real_with_hits[0], real_with_hits[1], real_with_hits[2]]
for k, s, h in real_with_hits:
    if len(h) >= 5 and len(picked) < 8:
        picked.append((k, s, h))
for k, s, h in real_with_hits:
    if any(hh['motif'] != h[0]['motif'] for hh in h) and len(picked) < 12:
        picked.append((k, s, h))
seen = set()
for k, s, h in picked:
    if k in seen:
        continue
    seen.add(k)
    add_ssr('real_' + k.replace('/', '_'), s,
            [(hh['start'], hh['end'], hh['motif'], hh['reps']) for hh in h])
# real template with no hits
for key, seq in tmpl.items():
    if not gff.get(tuple(key.rsplit('__', 1)), []):
        add_ssr('real_no_hits_' + key, seq, [])
        break
dump('ssr_cases.json', ssr_cases)

# ------------------------------------------------------------ build_region_specs
spec_cases = []
params_default = {'merge_gap': 12, 'anchor_len': 24, 'min_anchor': 8,
                  'min_ssr_len': 6, 'pad': 6}


def add_spec_case(name, template, hits, params=None):
    p = dict(params_default)
    if params:
        p.update(params)
    specs = measure.build_region_specs(template, hits, p['merge_gap'], p['anchor_len'],
                                       p['min_anchor'], p['min_ssr_len'], p['pad'])
    spec_cases.append({'name': name, 'template': template, 'hits': hits,
                       'params': p, 'expected': [spec_to_json(s) for s in specs]})


def mk_hit(start, end, motif, reps=None):
    unit = len(motif)
    if reps is None:
        reps = (end - start) // unit
    return {'start': start, 'end': end, 'motif': motif, 'unit': unit, 'reps': reps}


flank = 'ACGTTGCAAGCTTGCAGTCATGCA' + 'GGTACCAGTTAGC'  # 36
tmpl_two = flank + 'AC' * 8 + 'TTGACCGGTTAACCGGTTGGACCA' + 'ATG' * 5 + 'GCTTAGCGATCGATCGTACGATCGATCGA'
hits_two = [mk_hit(len(flank), len(flank) + 16, 'AC'),
            mk_hit(len(flank) + 16 + len('TTGACCGGTTAACCGGTTGGACCA'),
                   len(flank) + 16 + len('TTGACCGGTTAACCGGTTGGACCA') + 15, 'ATG')]
add_spec_case('synthetic_two_regions', tmpl_two, hits_two)
# nested / overlapping hits merged into one region with motif dedup
tmpl_merge = flank + 'GAAA' * 4 + 'GCTTAGC' + 'ACGT' * 5 + 'GCTTAGCGATCGATCGTACGATCGATCGA'
hits_merge = [mk_hit(len(flank), len(flank) + 16, 'GAAA', 4),
              mk_hit(len(flank) + 4, len(flank) + 16, 'AAAA', 3),
              mk_hit(len(flank) + 16 + 7, len(flank) + 16 + 7 + 20, 'ACGT', 5)]
add_spec_case('synthetic_merge_and_dedup', tmpl_merge, hits_merge)
# close but merge_gap bridged by small gap
tmpl_gap = flank + 'AC' * 6 + 'TTTT' + 'ATG' * 4 + 'GCTTAGCGATCGATCGTACGATCGATCGA'
hits_gap = [mk_hit(len(flank), len(flank) + 12, 'AC'),
            mk_hit(len(flank) + 16, len(flank) + 16 + 12, 'ATG')]
add_spec_case('synthetic_gap_merged', tmpl_gap, hits_gap)
add_spec_case('synthetic_gap_unmerged', tmpl_gap, hits_gap, {'merge_gap': 1})
# prefix + suffix fallback
tmpl_ps = 'AG' + 'AC' * 6 + 'T'
add_spec_case('synthetic_prefix_suffix', tmpl_ps, [mk_hit(2, 14, 'AC')])
# region with too-short SSR filtered out
add_spec_case('synthetic_short_hit_filtered', tmpl_two, [mk_hit(30, 34, 'AC')])
# region at very end with no tail -> skipped (mode_r None)
tmpl_end = flank + 'AC' * 6
add_spec_case('synthetic_unusable_right_end', tmpl_end,
              [mk_hit(len(flank), len(flank) + 12, 'AC')])
# real templates
for key in ['S01__PM01F', 'S02__PM28F', 'S17__PM25F', 'S07__PM18F', 'S18__PM40F']:
    key2 = tuple(key.rsplit('__', 1))
    add_spec_case('real_' + key, tmpl[key],
                  [{'start': h['start'], 'end': h['end'], 'motif': h['motif'],
                    'unit': h['unit'], 'reps': h['reps']}
                   for h in gff.get(key2, [])])
dump('build_region_specs_cases.json', spec_cases)

# -------------------------------------------------------------- measure_locus
measure_cases = []


def add_measure_case(name, seqs, template, hits, params=None):
    p = dict(params_default)
    if params:
        p.update(params)
    with tempfile.NamedTemporaryFile('w', suffix='.fastq', delete=False) as tf:
        for i, s in enumerate(seqs):
            tf.write(f'@r{i}\n{s}\n+\n' + 'I' * len(s) + '\n')
        fq = tf.name
    try:
        res = measure.measure_locus(fq, 'S', 'P', template,
                                    hits if template is not None else [],
                                    {'merge_gap': p['merge_gap'], 'anchor_len': p['anchor_len'],
                                     'min_anchor': p['min_anchor'], 'min_ssr_len': p['min_ssr_len'],
                                     'pad': p['pad']})
    finally:
        os.unlink(fq)
    measure_cases.append({
        'name': name, 'seqs': seqs, 'template': template, 'hits': hits, 'params': p,
        'expected': {
            'n_reads': res['n_reads'], 'template_len': res['template_len'],
            'raw_len_counts': [[int(k), int(v)] for k, v in sorted(res['raw_len_counts'].items())],
            'regions': [region_meas_to_json(r) for r in res.get('regions', [])],
            'vec_counts': vec_counts_to_json(res.get('vec_counts', {})),
        },
    })


# Synthetic reads for two-region template
def mutate(seq, start, old, new):
    assert seq[start:start + len(old)] == old, (start, old, seq[start:start + 50])
    return seq[:start] + new + seq[start + len(old):]


s1_start = hits_two[0]['start']
s1_end = hits_two[0]['end']
s2_start = hits_two[1]['start']
s2_end = hits_two[1]['end']
reads_two = []
reads_two += [tmpl_two] * 8
reads_two += [mutate(tmpl_two, s1_end - 2, 'AC', 'ACAC')] * 3          # region1 +2
reads_two += [mutate(tmpl_two, s1_end - 4, 'ACAC', '')] * 2            # region1 -4
reads_two += [mutate(tmpl_two, s2_end - 3, 'ATG', '')] * 4             # region2 -3
reads_two += [mutate(tmpl_two, s1_start, 'AC' * 8, 'AC' * 58)] * 2     # region1 +100
reads_two += ['GGGGGGGGGG' + tmpl_two + 'CCCCCCCCCC'] * 2              # flanking junk
reads_two += [mutate(tmpl_two, s1_start, 'AC' * 8, 'GT' * 8)] * 2      # anchor still ok, region diff
reads_two += [tmpl_two[:10] + 'N' * 30 + tmpl_two[40:]] * 3            # left anchor region1 broken
reads_two += [tmpl_two[:s2_start - 30] + 'N' * 30 + tmpl_two[s2_start:]] * 2  # r1 left anchor of reg2 broken
reads_two += [tmpl_two[:20]]                                            # truncated read
add_measure_case('synthetic_two_regions', reads_two, tmpl_two, hits_two)

# Synthetic prefix+suffix template
reads_ps = [tmpl_ps] * 5 + [mutate(tmpl_ps, 2, 'AC' * 6, 'AC' * 8)] * 3 + \
           [tmpl_ps + 'GGGGGG'] * 2 + ['A'] * 2
add_measure_case('synthetic_prefix_suffix', reads_ps, tmpl_ps,
                 [mk_hit(2, 14, 'AC')])

# Real loci from baseline outputs.
ss_map = {x['sample']: x['20261208_Run0001']
          for x in csv.DictReader(open(os.path.join(ROOT, 'pipeline', 'ssr_region_ml',
                                                    'sample_sheet.tsv')), delimiter='\t')}
amp = os.path.join(RUN, 'amplicut', '20261208_Run0001')
real_loci = [('S20', 'PM37F'), ('S12', 'PM02F'), ('S21', 'PM32F'), ('S02', 'PM27F'),
             ('S23', 'PM37F'), ('S07', 'PM18F'), ('S18', 'PM40F'),
             ('S02', 'PM28F'), ('S17', 'PM25F')]
for sample, primer in real_loci:
    key = f'{sample}__{primer}'
    fq = os.path.join(amp, f'{ss_map[sample]}__{primer}.fastq')
    seqs = []
    if os.path.exists(fq):
        with open(fq) as f:
            for i, line in enumerate(f):
                if i % 4 == 1:
                    seqs.append(line.strip())
    hits = [{'start': h['start'], 'end': h['end'], 'motif': h['motif'],
             'unit': h['unit'], 'reps': h['reps']}
            for h in gff.get((sample, primer), [])]
    add_measure_case('real_' + key, seqs, tmpl.get(key), hits)
# real locus with template but missing/empty fastq
empty_key = 'S01__PM02F'
add_measure_case('real_missing_fastq', [], tmpl.get(empty_key), [])
# template None with reads
add_measure_case('synthetic_no_template', [tmpl_two, tmpl_two], None, [])
dump('measure_cases.json', measure_cases)

# ------------------------------------------------------------------- kernel
bank = kernel.GenericBank(os.path.join(PANEL, 'unit_copy_delta_distribution.tsv'),
                          os.path.join(PANEL, 'unit_copy_stats.tsv'),
                          sigma=2.5, temper=0.8, floor=1e-4)
kernel_cases = []
logk_cases = []
for unit, allele_len in [(2, 6), (2, 15), (2, 3), (2, 100), (3, 15), (3, 20),
                         (4, 35), (4, 4), (5, 40), (6, 24), (6, 9), (7, 21), (1, 12)]:
    arr = bank.logk_for(unit, allele_len)
    logk_cases.append({'unit': unit, 'allele_len': allele_len,
                       'arr': [float(x) for x in arr]})
dump('kernel_logk_cases.json', logk_cases)
matrix_cases = []
for unit, obs, alleles in [
    (2, [6.0, 7.0, 8.0, 10.0, 200.0], [6, 8, 10]),
    (3, [9.0, 12.5, 11.5, 13.0, 0.0], [9, 12, 15]),
    (4, [10.0, 20.0, 30.0], [10, 14, 18]),
    (6, [18.0], [18, 24]),
]:
    m = bank.kernel_matrix(unit, np.array(obs, dtype=float), alleles)
    matrix_cases.append({'unit': unit, 'obs_lens': obs, 'alleles': alleles,
                         'matrix': [[float(x) for x in row] for row in m]})
dump('kernel_matrix_cases.json', matrix_cases)

# -------------------------------------------------------- genotype call_region
opts = genotype.FIXED_OPTS
pickle_path = os.path.join(RUN, 'work', 'measure_20261208_Run0001.pkl')
cache = pickle.load(open(pickle_path, 'rb'))


def norm_region_expected(rc):
    return {
        'alleles': rc.get('alleles'),
        'zygosity': rc.get('zygosity', 'no_call'),
        'n': int(rc.get('n', 0)),
        'hom_ll': float(rc.get('hom_ll', 0.0)),
        'het_ll': float(rc.get('het_ll', 0.0)),
        'lr': float(rc.get('lr', 0.0)),
        'minor_frac': float(rc.get('minor_frac', 0.0)),
        'minor_reads': float(rc.get('minor_reads', 0.0)),
        'best_hom': int(rc.get('best_hom', 0)),
        'best_het': list(rc.get('best_het', [0, 0])),
        'w': float(rc.get('w', 0.0)),
        'resp': [[int(k), int(v)] for k, v in sorted(rc.get('resp', {}).items())],
        'cand_range': rc.get('cand_range'),
    }


region_cases = []


def add_region_case(name, counts, unit, span):
    rc = genotype.call_region(dict(counts), unit, span, bank, opts)
    region_cases.append({
        'name': name, 'counts': [[int(k), int(v)] for k, v in sorted(counts.items())],
        'unit': unit, 'span': span, 'expected': norm_region_expected(rc),
    })


# Synthetic edge cases
add_region_case('empty_counts', {}, 3, 12)
add_region_case('hom_clear', {10: 50, 11: 1, 9: 1}, 2, 10)
add_region_case('het_clear', {10: 60, 14: 55, 11: 1, 13: 2}, 4, 10)
add_region_case('het_adjacent', {10: 60, 12: 55, 11: 1}, 2, 10)
add_region_case('het_adjacent_below_minor', {10: 80, 12: 25}, 2, 10)
add_region_case('hom_single_allele', {12: 20}, 3, 12)
add_region_case('outlier_trimmed', {10: 50, 12: 20, 300: 1000}, 2, 10)
add_region_case('wide_off_grid', {10: 30, 11: 25, 13: 20, 15: 18, 17: 15, 20: 12}, 2, 9)
add_region_case('wide_span_over_max_width', {10: 30, 15: 20, 250: 18, 300: 12, 400: 10}, 3, 12)
add_region_case('adjacent_boundary_minor', {10: 75, 12: 50}, 2, 10)
# Real region cases sampled for diversity
selected = []
seen_sig = set()
for key, rec in sorted(cache.items()):
    for rg in rec.get('regions', []):
        counts = rg.get('counts_adj', {})
        if not counts:
            continue
        res = genotype.call_region(counts, rg['unit'], rg['span'], bank, opts)
        zyg = res['zygosity']
        sig = (zyg, tuple(res.get('alleles') or []), len(res.get('resp', {})) > 0)
        if sig in seen_sig and len(selected) >= 12:
            continue
        if len(selected) >= 28:
            break
        seen_sig.add(sig)
        selected.append((f"real_{key[0]}_{key[1]}_r{rg['idx']}", counts, rg['unit'], rg['span']))
    if len(selected) >= 28:
        break
for name, counts, unit, span in selected:
    add_region_case(name, counts, unit, span)
dump('genotype_region_cases.json', region_cases)

# ------------------------------------------------------- genotype_locus
locus_cases = []


def rust_region_summary(summary, rec_json):
    """Rust emits region unit after zygosity: R0:12:hom:unit=4."""
    if not summary or summary.startswith('NO_SSR'):
        return summary
    parts = []
    for seg in summary.split(';'):
        j = int(seg.split(':', 1)[0][1:])
        motifs = rec_json['regions'][j]['spec']['motifs']
        seqs = []
        for tok in motifs.split(';'):
            seq = tok.split('x', 1)[0]
            if seq and seq not in seqs:
                seqs.append(seq)
        parts.append(f"{seg}:unit={','.join(seqs)}")
    return ';'.join(parts)


def add_locus_case(name, rec, raw_python_rec=None):
    rc_py = raw_python_rec if raw_python_rec is not None else rec
    res = genotype.genotype_locus(rc_py, bank, opts)
    rec_json = rec_to_json(rec)
    locus_cases.append({
        'name': name,
        'rec': rec_json,
        'expected': {
            'genotype': res['genotype'],
            'zygosity': res['zygosity'],
            'alleles': res['alleles'],
            'region_summary': rust_region_summary(res['region_summary'], rec_json),
            'phase_support': int(res['phase_support']),
            'n_reads': int(rec['n_reads']),
            'n_regions': len(rec.get('regions', [])),
            'template_len': int(rec['template_len']),
        },
    })


real_locus_pick = ['S01__PM01F', 'S02__PM28F', 'S17__PM25F', 'S03__PM03F',
                   'S03__PM07F', 'S03__PM11F', 'S03__PM26F', 'S04__PM07F',
                   'S01__PM02F']
# Add a no-region-with-reads and a NO_SSR called locus
for key, rec in sorted(cache.items()):
    if not rec.get('regions') and rec['n_reads'] > 0:
        real_locus_pick.append(key[0] + '__' + key[1])
        if len(real_locus_pick) >= 12:
            break
for key, rec in sorted(cache.items()):
    if not rec.get('regions') and rec['n_reads'] > 0:
        res = genotype.genotype_locus(rec, bank, opts)
        if res['genotype'] != '.':
            real_locus_pick.append(key[0] + '__' + key[1])
            break
seen_l = set()
for key in real_locus_pick:
    if key in seen_l:
        continue
    seen_l.add(key)
    s, p = key.split('__')
    rec = cache.get((s, p))
    if rec is None:
        # template but no fastq or vice versa: construct from pkl if present
        continue
    add_locus_case('real_' + key, rec)

# Synthetic: one region with empty counts, second hom
syn_spec = measure.build_region_specs(tmpl_two, hits_two, 12, 24, 8, 6, 6)


def mk_region_meas(spec_idx, counts_adj, k_left=6, k_right=6):
    s = syn_spec[spec_idx]
    d = dict(s)
    d['hits'] = []
    d.update({'k_left': k_left, 'k_right': k_right,
              'counts_adj': dict(counts_adj), 'counts_ext': {}, 'counts_raw': {},
              'counts': dict(counts_adj), 'n_missing': 0})
    return d


def wrap_rec(barcode, primer, regions, vec_counts=None, raw_len_counts=None):
    return {
        'sample': barcode, 'primer': primer,
        'n_reads': sum(sum(r['counts_adj'].values()) for r in regions),
        'template_len': len(tmpl_two),
        'raw_len_counts': raw_len_counts or {},
        'regions': regions,
        'vec_counts': vec_counts or {},
    }


regA = mk_region_meas(0, {16: 60, 20: 55}, k_left=6, k_right=6)
regB = mk_region_meas(1, {15: 90, 18: 4}, k_left=6, k_right=6)
rec_syn = wrap_rec('SYN_A', 'P', [regA, regB])
add_locus_case('synthetic_two_region_hom', rec_syn)

# synthetic phased het rec
regA_het = mk_region_meas(0, {16: 55, 18: 50}, k_left=6, k_right=6)
regB_het = mk_region_meas(1, {15: 52, 18: 48}, k_left=6, k_right=6)
vec = {(16, 15): 45, (18, 18): 44, (16, 18): 6, (18, 15): 5}
rec_phased = wrap_rec('SYN_B', 'P', [regA_het, regB_het], vec_counts=vec)
add_locus_case('synthetic_phased_het', rec_phased)

# synthetic empty first region, second hom
regEmpty = mk_region_meas(0, {})
rec_empty_region = wrap_rec('SYN_C', 'P', [regEmpty, regB])
add_locus_case('synthetic_empty_region', rec_empty_region)

# synthetic all regions empty -> no call
rec_all_empty = wrap_rec('SYN_D', 'P', [mk_region_meas(0, {}), mk_region_meas(1, {})])
add_locus_case('synthetic_all_regions_empty', rec_all_empty)

# NO_SSR whole branches
rec_nos = {'sample': 'SYN_E', 'primer': 'P', 'n_reads': 12, 'template_len': 180,
           'raw_len_counts': {180: 6, 182: 4, 174: 2}, 'regions': [],
           'vec_counts': {}}
add_locus_case('synthetic_no_ssr_hom', rec_nos)
rec_nos_empty = {'sample': 'SYN_F', 'primer': 'P', 'n_reads': 0, 'template_len': 0,
                 'raw_len_counts': {}, 'regions': [], 'vec_counts': {}}
add_locus_case('synthetic_no_ssr_empty', rec_nos_empty)
rec_nos_het = {'sample': 'SYN_G', 'primer': 'P', 'n_reads': 100, 'template_len': 180,
               'raw_len_counts': {180: 50, 186: 45, 181: 1, 185: 1}, 'regions': [],
               'vec_counts': {}}
add_locus_case('synthetic_no_ssr_het', rec_nos_het)
# synthetic multi-region where phase yields equal haplotype sums -> hom
regA_het2 = mk_region_meas(0, {16: 55, 18: 50}, k_left=6, k_right=6)
regB_het2 = mk_region_meas(1, {15: 52, 18: 48}, k_left=6, k_right=6)
vec_eq = {(16, 15): 40, (18, 18): 30, (16, 18): 20, (18, 15): 10}
rec_eq = wrap_rec('SYN_H', 'P', [regA_het2, regB_het2], vec_counts=vec_eq)
add_locus_case('synthetic_phased_equal_sum', rec_eq)
# synthetic three-region phasing, middle no-call
regHet = mk_region_meas(0, {16: 55, 18: 50}, k_left=6, k_right=6)
regMid = mk_region_meas(1, {})
rec_mid = wrap_rec('SYN_I', 'P', [regHet, regMid])
add_locus_case('synthetic_called_plus_nocall', rec_mid)

dump('genotype_locus_cases.json', locus_cases)

# calls TSV golden from locus cases (using Python write_calls)
calls = {}
cache_for_calls = {}
for case in locus_cases:
    recj = case['rec']
    s, p = recj['barcode'], recj['primer']
    # reconstruct a Python rec from JSON fixture (keys as ints)
    py_regions = []
    for rg in recj['regions']:
        spec = dict(rg['spec'])
        d = dict(spec)
        d.update({k: rg[k] for k in ['k_left', 'k_right', 'n_missing']})
        d['hits'] = []
        for ck in ['counts_adj', 'counts_ext', 'counts_raw', 'counts']:
            d[ck] = {int(a): int(b) for a, b in rg[ck]}
        py_regions.append(d)
    py_rec = {
        'sample': s, 'primer': p, 'n_reads': recj['n_reads'],
        'template_len': recj['template_len'],
        'raw_len_counts': {int(a): int(b) for a, b in recj['raw_len_counts']},
        'regions': py_regions,
        'vec_counts': {tuple(v['vec']): int(v['count']) for v in recj['vec_counts']},
    }
    cache_for_calls[(s, p)] = py_rec
    call = genotype.genotype_locus(py_rec, bank, opts)
    call['region_summary'] = rust_region_summary(call['region_summary'], recj)
    calls[(s, p)] = call
tsv_path = os.path.join(FIX, 'calls_expected.tsv')
genotype.write_calls(tsv_path, calls, cache_for_calls)
print('wrote', tsv_path, os.path.getsize(tsv_path))

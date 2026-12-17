//! Per-region mixture model, decision rules, multi-region phasing and TSV
//! output (S5).

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};

use crate::kernel::GenericBank;
use crate::model::{LocusCall, LocusMeasurement, Zygosity};

#[derive(Clone, Debug, PartialEq)]
pub struct GenotypeOpts {
    pub auto_grid_frac: f64,
    pub cand_min_frac: f64,
    pub lr_thresh: f64,
    pub dlln_thresh: Option<f64>,
    pub dlln_adj: Option<f64>,
    pub min_minor: f64,
    pub adj_minor: f64,
    pub min_minor_reads: f64,
    pub em_iter: usize,
    pub phase_conf: f64,
    pub pair_min_gap: usize,
    pub max_width: usize,
}

impl Default for GenotypeOpts {
    fn default() -> Self {
        Self {
            auto_grid_frac: 0.75,
            cand_min_frac: 0.05,
            lr_thresh: 30.0,
            dlln_thresh: Some(0.5),
            dlln_adj: Some(0.40),
            min_minor: 0.15,
            adj_minor: 0.40,
            min_minor_reads: 10.0,
            em_iter: 25,
            phase_conf: 5.0,
            pair_min_gap: 1,
            max_width: 100,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct RegionCall {
    pub region_idx: usize,
    pub motifs: String,
    pub unit: usize,
    pub alleles: Option<Vec<i32>>,
    pub zygosity: Zygosity,
    pub n: u64,
    pub hom_ll: f64,
    pub het_ll: f64,
    pub lr: f64,
    pub minor_frac: f64,
    pub minor_reads: f64,
    pub best_hom: i32,
    pub best_het: [i32; 2],
    pub w: f64,
    pub resp: BTreeMap<i32, u8>,
    pub cand_range: Option<[i32; 2]>,
}

const CALLS_HEADER: &str = "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n";

fn zygosity_str(zygosity: Zygosity) -> &'static str {
    match zygosity {
        Zygosity::Hom => "hom",
        Zygosity::Het => "het",
        Zygosity::NoCall => "no_call",
    }
}

fn trim_outliers(counts: &BTreeMap<i32, u64>) -> BTreeMap<i32, u64> {
    if counts.is_empty() {
        return BTreeMap::new();
    }
    let tot: u64 = counts.values().sum();
    let mut acc: u64 = 0;
    let mut med = *counts.keys().next().unwrap();
    for (&l, &c) in counts {
        acc += c;
        if acc as f64 >= tot as f64 / 2.0 {
            med = l;
            break;
        }
    }
    let out: BTreeMap<i32, u64> = counts
        .iter()
        .filter(|&(&l, _)| ((l as i64) - (med as i64)).abs() <= 120)
        .map(|(&l, &c)| (l, c))
        .collect();
    if out.is_empty() {
        counts.clone()
    } else {
        out
    }
}

fn logaddexp(a: f64, b: f64) -> f64 {
    if a == b {
        return a + std::f64::consts::LN_2;
    }
    let m = if a > b { a } else { b };
    if m.is_infinite() {
        return m;
    }
    m + (-(a - b).abs()).exp().ln_1p()
}

fn empty_region_call(unit: usize) -> RegionCall {
    RegionCall {
        region_idx: 0,
        motifs: String::new(),
        unit,
        alleles: None,
        zygosity: Zygosity::NoCall,
        n: 0,
        hom_ll: 0.0,
        het_ll: 0.0,
        lr: 0.0,
        minor_frac: 0.0,
        minor_reads: 0.0,
        best_hom: 0,
        best_het: [0, 0],
        w: 0.0,
        resp: BTreeMap::new(),
        cand_range: None,
    }
}

pub fn call_region(
    counts: &BTreeMap<i32, u64>,
    unit: usize,
    span: usize,
    bank: &GenericBank,
    opts: &GenotypeOpts,
) -> RegionCall {
    let trimmed = trim_outliers(counts);
    if trimmed.is_empty() {
        return empty_region_call(unit);
    }

    let obs: Vec<i32> = trimmed.keys().copied().collect();
    let obs_f64: Vec<f64> = obs.iter().map(|&l| l as f64).collect();
    let cnt: Vec<f64> = trimmed.values().map(|&c| c as f64).collect();
    let n: f64 = cnt.iter().sum();
    let min_l = *obs.first().unwrap();
    let max_l = *obs.last().unwrap();

    // grid='auto'
    let mut grid_unit = false;
    if unit > 0 {
        let base0 = (span % unit) as i64;
        let unit_i = unit as i64;
        let mut ongrid = 0.0f64;
        for (&l, &c) in obs.iter().zip(cnt.iter()) {
            if ((l as i64) - base0).rem_euclid(unit_i) == 0 {
                ongrid += c;
            }
        }
        grid_unit = ongrid / n >= opts.auto_grid_frac;
    }

    let (all_cands, support): (Vec<i32>, BTreeMap<i32, u64>) = if grid_unit {
        let base = (span % unit) as i32;
        let unit_i = unit as i32;
        let mut all_cands: Vec<i32> = ((min_l - 1)..=(max_l + 1))
            .filter(|a| a.rem_euclid(unit_i) == base)
            .collect();
        if all_cands.is_empty() {
            all_cands = (min_l..=max_l).collect();
        }
        let mut support: BTreeMap<i32, u64> = BTreeMap::new();
        for (&l, &c) in &trimmed {
            let q = ((l as f64 - base as f64) / unit as f64).round_ties_even() as i32;
            let a = q * unit_i + base;
            *support.entry(a).or_insert(0) += c;
        }
        (all_cands, support)
    } else {
        let all_cands: Vec<i32> = if (max_l as i64 - min_l as i64) <= opts.max_width as i64 {
            (min_l..=max_l).collect()
        } else {
            obs.clone()
        };
        (all_cands, trimmed.clone())
    };

    // cand_mode='support'
    let min_support = 2.0f64.max(opts.cand_min_frac * n);
    let mut cands: Vec<i32> = all_cands
        .iter()
        .copied()
        .filter(|a| (support.get(a).copied().unwrap_or(0) as f64) >= min_support)
        .collect();
    if cands.is_empty() {
        cands = all_cands;
    }

    let log_p = bank.kernel_matrix(unit, &obs_f64, &cands);
    let c_count = cands.len();

    let mut hom_ll = vec![0.0f64; c_count];
    for (i, &ci) in cnt.iter().enumerate() {
        for (j, &lp) in log_p[i].iter().enumerate() {
            hom_ll[j] += ci * lp;
        }
    }
    let mut ibest_hom = 0usize;
    for j in 1..c_count {
        if hom_ll[j] > hom_ll[ibest_hom] {
            ibest_hom = j;
        }
    }
    let best_hom_ll = hom_ll[ibest_hom];
    let best_hom_a = cands[ibest_hom];

    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for i in 0..c_count {
        for j in (i + opts.pair_min_gap)..c_count {
            pairs.push((i, j));
        }
    }

    if pairs.is_empty() {
        return RegionCall {
            region_idx: 0,
            motifs: String::new(),
            unit,
            alleles: Some(vec![best_hom_a]),
            zygosity: Zygosity::Hom,
            n: n as u64,
            hom_ll: best_hom_ll,
            het_ll: best_hom_ll,
            lr: 0.0,
            minor_frac: 0.0,
            minor_reads: 0.0,
            best_hom: best_hom_a,
            best_het: [best_hom_a, best_hom_a],
            w: 0.0,
            resp: BTreeMap::new(),
            cand_range: None,
        };
    }

    // EM for mixture weights
    let p_count = pairs.len();
    let mut w = vec![0.5f64; p_count];
    for _ in 0..opts.em_iter {
        let logw: Vec<f64> = w.iter().map(|x| x.ln()).collect();
        let log1w: Vec<f64> = w.iter().map(|x| (-*x).ln_1p()).collect();
        let mut w_new = vec![0.0f64; p_count];
        for p in 0..p_count {
            let (ia, ib) = pairs[p];
            let lw = logw[p];
            let l1w = log1w[p];
            let mut num = 0.0f64;
            for (i, &ci) in cnt.iter().enumerate() {
                let a = lw + log_p[i][ia];
                let b = l1w + log_p[i][ib];
                let lm = logaddexp(a, b);
                let r = (a - lm).exp();
                num += ci * r;
            }
            w_new[p] = (num / n).clamp(0.01, 0.99);
        }
        let mut max_abs = 0.0f64;
        for p in 0..p_count {
            let d = (w_new[p] - w[p]).abs();
            if d > max_abs {
                max_abs = d;
            }
        }
        w = w_new;
        if max_abs < 1e-5 {
            break;
        }
    }

    let logw: Vec<f64> = w.iter().map(|x| x.ln()).collect();
    let log1w: Vec<f64> = w.iter().map(|x| (-*x).ln_1p()).collect();
    let mut ll = vec![0.0f64; p_count];
    for p in 0..p_count {
        let (ia, ib) = pairs[p];
        let lw = logw[p];
        let l1w = log1w[p];
        let mut total = 0.0f64;
        for (i, &ci) in cnt.iter().enumerate() {
            let a = lw + log_p[i][ia];
            let b = l1w + log_p[i][ib];
            total += ci * logaddexp(a, b);
        }
        ll[p] = total;
    }
    let mut ip = 0usize;
    for p in 1..p_count {
        if ll[p] > ll[ip] {
            ip = p;
        }
    }
    let best_het_ll = ll[ip];
    let a_idx = pairs[ip].0;
    let b_idx = pairs[ip].1;
    let a_val = cands[a_idx];
    let b_val = cands[b_idx];
    let wb = w[ip];

    let minor_frac = wb.min(1.0 - wb);
    let minor_reads = n * minor_frac;
    let lr = 2.0 * (best_het_ll - best_hom_ll);
    let diff = (a_val - b_val).abs();
    let is_adjacent = (diff as usize) <= unit;
    let mut minor_req = opts.min_minor;
    if is_adjacent {
        minor_req = minor_req.max(opts.adj_minor);
    }
    let mut het = lr >= opts.lr_thresh
        && minor_frac >= minor_req
        && minor_reads >= opts.min_minor_reads
        && a_val != b_val;
    if let Some(dthr) = opts.dlln_thresh {
        let t = if is_adjacent {
            opts.dlln_adj.unwrap_or(dthr)
        } else {
            dthr
        };
        het = het && (lr / (2.0 * n) >= t);
    }

    let mut resp = BTreeMap::new();
    let (alleles_out, zygosity) = if het {
        let log_wa = wb.max(1e-12).ln();
        let log_wb = (1.0 - wb).max(1e-12).ln();
        let phase_thr = opts.phase_conf.ln();
        for (k, &l) in obs.iter().enumerate() {
            let la = log_p[k][a_idx] + log_wa;
            let lb = log_p[k][b_idx] + log_wb;
            let dd = la - lb;
            if dd.abs() >= phase_thr {
                resp.insert(l, if dd > 0.0 { 0 } else { 1 });
            }
        }
        let mut out = vec![a_val, b_val];
        out.sort_unstable();
        (out, Zygosity::Het)
    } else {
        (vec![best_hom_a], Zygosity::Hom)
    };

    RegionCall {
        region_idx: 0,
        motifs: String::new(),
        unit,
        alleles: Some(alleles_out),
        zygosity,
        n: n as u64,
        hom_ll: best_hom_ll,
        het_ll: best_het_ll,
        lr,
        minor_frac,
        minor_reads,
        best_hom: best_hom_a,
        best_het: [a_val, b_val],
        w: wb,
        resp,
        cand_range: Some([cands[0], *cands.last().unwrap()]),
    }
}

/// Distinct repeat-unit sequences from a region's motif spec (e.g.
/// `TCTGx3` -> `TCTG`, `TAx3;TATx3` -> `TA,TAT`).
fn unit_sequence(motifs: &str) -> String {
    let mut seen = Vec::new();
    for tok in motifs.split(';') {
        let seq = tok.split_once('x').map(|(m, _)| m).unwrap_or(tok);
        if !seq.is_empty() && !seen.iter().any(|s| s == seq) {
            seen.push(seq.to_string());
        }
    }
    seen.join(",")
}

struct MergedCall {
    genotype: String,
    zygosity: Zygosity,
    alleles: Option<Vec<i32>>,
    region_summary: String,
    phase_support: u64,
}

fn merge_regions(
    region_calls: &[RegionCall],
    vec_counts: &BTreeMap<Vec<i32>, u64>,
    _opts: &GenotypeOpts,
) -> MergedCall {
    let no_call = || MergedCall {
        genotype: ".".to_string(),
        zygosity: Zygosity::NoCall,
        alleles: None,
        region_summary: String::new(),
        phase_support: 0,
    };
    if region_calls.is_empty() {
        return no_call();
    }
    let called: Vec<(usize, &RegionCall)> = region_calls
        .iter()
        .enumerate()
        .filter(|(_, rc)| rc.alleles.is_some())
        .collect();
    if called.is_empty() {
        return no_call();
    }
    let het_pos: Vec<(usize, &RegionCall)> = called
        .iter()
        .copied()
        .filter(|(_, rc)| rc.alleles.as_ref().is_some_and(|alleles| alleles.len() > 1))
        .collect();
    let mut base_sum = 0i32;
    for (_, rc) in &called {
        if let Some(alleles) = &rc.alleles {
            if alleles.len() == 1 {
                base_sum += alleles[0];
            }
        }
    }
    let summary = called
        .iter()
        .map(|(j, rc)| {
            let alleles = rc
                .alleles
                .as_ref()
                .map(|al| {
                    al.iter()
                        .map(|a| a.to_string())
                        .collect::<Vec<_>>()
                        .join("/")
                })
                .unwrap_or_default();
            format!(
                "R{j}:{alleles}:{}:unit={}",
                zygosity_str(rc.zygosity),
                unit_sequence(&rc.motifs)
            )
        })
        .collect::<Vec<_>>()
        .join(";");
    if het_pos.is_empty() {
        return MergedCall {
            genotype: base_sum.to_string(),
            zygosity: Zygosity::Hom,
            alleles: Some(vec![base_sum]),
            region_summary: summary,
            phase_support: 0,
        };
    }

    let k = het_pos.len();
    let mut combo: BTreeMap<Vec<u8>, u64> = BTreeMap::new();
    for (vec, &c) in vec_counts {
        if vec.len() != region_calls.len() {
            continue;
        }
        let mut roles = Vec::with_capacity(k);
        let mut ok = true;
        for (j, rc) in &het_pos {
            let v = vec[*j];
            if let Some(role) = rc.resp.get(&v) {
                roles.push(*role);
            } else {
                let mut alleles = rc.alleles.clone().unwrap_or_default();
                alleles.sort_unstable();
                if v == alleles[0] {
                    roles.push(0);
                } else if v == alleles[1] {
                    roles.push(1);
                } else {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            *combo.entry(roles).or_insert(0) += c;
        }
    }

    let mask_count: usize = if k > 1 { 1usize << (k - 1) } else { 1 };
    let mut best_score: i64 = -1;
    let mut best_assign: Option<(Vec<u8>, Vec<u8>)> = None;
    for mask in 0..mask_count {
        let mut r1 = vec![0u8; k];
        for (t, slot) in r1.iter_mut().enumerate().skip(1) {
            *slot = ((mask >> (t - 1)) & 1) as u8;
        }
        let r2: Vec<u8> = r1.iter().map(|x| 1u8 - *x).collect();
        let score = combo.get(&r1).copied().unwrap_or(0) + combo.get(&r2).copied().unwrap_or(0);
        if score as i64 > best_score {
            best_score = score as i64;
            best_assign = Some((r1, r2));
        }
    }
    let (r1, r2) = best_assign.expect("mask enumeration is non-empty");

    let haplotype_sum = |rr: &[u8]| -> i32 {
        let mut s = base_sum;
        for (idx, (_, rc)) in het_pos.iter().enumerate() {
            let mut alleles = rc.alleles.clone().unwrap_or_default();
            alleles.sort_unstable();
            s += alleles[rr[idx] as usize];
        }
        s
    };
    let h1 = haplotype_sum(&r1);
    let h2 = haplotype_sum(&r2);
    let (s1, s2) = if h1 <= h2 { (h1, h2) } else { (h2, h1) };
    let alleles = if s1 == s2 { vec![s1] } else { vec![s1, s2] };
    let zygosity = if alleles.len() == 2 {
        Zygosity::Het
    } else {
        Zygosity::Hom
    };
    let genotype = alleles
        .iter()
        .map(|a| a.to_string())
        .collect::<Vec<_>>()
        .join("/");
    MergedCall {
        genotype,
        zygosity,
        alleles: Some(alleles),
        region_summary: summary,
        phase_support: best_score as u64,
    }
}

pub fn genotype_locus(
    rec: &LocusMeasurement,
    bank: &GenericBank,
    opts: &GenotypeOpts,
) -> LocusCall {
    if !rec.regions.is_empty() {
        let mut region_calls = Vec::with_capacity(rec.regions.len());
        for rg in &rec.regions {
            let mut rc = call_region(&rg.counts_adj, rg.spec.unit, rg.spec.span, bank, opts);
            rc.region_idx = rg.spec.idx;
            rc.motifs = rg.spec.motifs.clone();
            rc.unit = rg.spec.unit;
            region_calls.push(rc);
        }
        let merged = merge_regions(&region_calls, &rec.vec_counts, opts);
        return LocusCall {
            barcode: rec.barcode.clone(),
            primer: rec.primer.clone(),
            genotype: merged.genotype,
            zygosity: merged.zygosity,
            alleles: merged.alleles,
            region_summary: merged.region_summary,
            phase_support: merged.phase_support,
            n_reads: rec.n_reads,
            n_regions: rec.regions.len(),
            template_len: rec.template_len,
        };
    }

    let no_call = |region_summary: &str| LocusCall {
        barcode: rec.barcode.clone(),
        primer: rec.primer.clone(),
        genotype: ".".to_string(),
        zygosity: Zygosity::NoCall,
        alleles: None,
        region_summary: region_summary.to_string(),
        phase_support: 0,
        n_reads: rec.n_reads,
        n_regions: rec.regions.len(),
        template_len: rec.template_len,
    };
    if rec.raw_len_counts.is_empty() {
        return no_call("NO_SSR(whole):.");
    }
    let counts: BTreeMap<i32, u64> = rec
        .raw_len_counts
        .iter()
        .map(|(&l, &c)| (l as i32, c))
        .collect();
    let tot: u64 = rec.raw_len_counts.values().sum();
    let mut acc: u64 = 0;
    let mut medlen = *rec.raw_len_counts.keys().next().unwrap();
    for (&l, &c) in &rec.raw_len_counts {
        acc += c;
        if acc as f64 >= tot as f64 / 2.0 {
            medlen = l;
            break;
        }
    }
    let rc = call_region(&counts, 3, medlen, bank, opts);
    let zygosity = rc.zygosity;
    let Some(alleles) = rc.alleles else {
        return no_call("NO_SSR(whole):.");
    };
    let joined = alleles
        .iter()
        .map(|a| a.to_string())
        .collect::<Vec<_>>()
        .join("/");
    let region_summary = format!("NO_SSR(whole):{joined}:{}", zygosity_str(zygosity));
    LocusCall {
        barcode: rec.barcode.clone(),
        primer: rec.primer.clone(),
        genotype: joined,
        zygosity,
        alleles: Some(alleles),
        region_summary,
        phase_support: 0,
        n_reads: rec.n_reads,
        n_regions: rec.regions.len(),
        template_len: rec.template_len,
    }
}

fn tsv_field(field: &str) -> String {
    if field
        .bytes()
        .any(|b| matches!(b, b'\t' | b'"' | b'\r' | b'\n'))
    {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

pub fn write_calls_tsv(
    path: &Path,
    calls: &[LocusCall],
    measurements: &[LocusMeasurement],
) -> Result<()> {
    let mut sorted: Vec<&LocusCall> = calls.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str()).cmp(&(b.barcode.as_str(), b.primer.as_str()))
    });

    let mut by_key: HashMap<(&str, &str), &LocusMeasurement> = HashMap::new();
    for m in measurements {
        by_key.insert((m.barcode.as_str(), m.primer.as_str()), m);
    }

    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut writer = BufWriter::new(file);
    writer
        .write_all(CALLS_HEADER.as_bytes())
        .with_context(|| format!("write {}", path.display()))?;

    for call in sorted {
        let rec = by_key
            .get(&(call.barcode.as_str(), call.primer.as_str()))
            .copied();
        let (n_reads, n_regions, template_len) = match rec {
            Some(m) => (
                m.n_reads.to_string(),
                m.regions.len().to_string(),
                m.template_len.to_string(),
            ),
            None => ("0".to_string(), "0".to_string(), String::new()),
        };
        let phase_support = call.phase_support.to_string();
        let fields = [
            call.barcode.as_str(),
            call.primer.as_str(),
            call.genotype.as_str(),
            zygosity_str(call.zygosity),
            "ssr_region",
            n_reads.as_str(),
            n_regions.as_str(),
            template_len.as_str(),
            phase_support.as_str(),
            call.region_summary.as_str(),
        ];
        let line = fields
            .iter()
            .map(|field| tsv_field(field))
            .collect::<Vec<_>>()
            .join("\t");
        writer
            .write_all(line.as_bytes())
            .with_context(|| format!("write {}", path.display()))?;
        writer
            .write_all(b"\n")
            .with_context(|| format!("write {}", path.display()))?;
    }
    writer
        .flush()
        .with_context(|| format!("flush {}", path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{AnchorMode, RegionMeasurement, RegionSpec};
    use serde_json::Value;
    use std::fs;
    use std::path::PathBuf;

    fn fixture_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join(name)
    }

    fn parse_json(name: &str) -> Value {
        let text = fs::read_to_string(fixture_path(name)).unwrap();
        serde_json::from_str(&text).unwrap()
    }

    fn parse_counts_i32(value: &Value) -> BTreeMap<i32, u64> {
        let mut out = BTreeMap::new();
        for pair in value.as_array().unwrap() {
            let pair = pair.as_array().unwrap();
            out.insert(pair[0].as_i64().unwrap() as i32, pair[1].as_u64().unwrap());
        }
        out
    }

    fn parse_counts_usize(value: &Value) -> BTreeMap<usize, u64> {
        let mut out = BTreeMap::new();
        for pair in value.as_array().unwrap() {
            let pair = pair.as_array().unwrap();
            out.insert(
                pair[0].as_u64().unwrap() as usize,
                pair[1].as_u64().unwrap(),
            );
        }
        out
    }

    fn parse_zygosity(value: &str) -> Zygosity {
        match value {
            "hom" => Zygosity::Hom,
            "het" => Zygosity::Het,
            "no_call" => Zygosity::NoCall,
            other => panic!("unknown zygosity {other}"),
        }
    }

    fn parse_anchor_mode(value: &str) -> AnchorMode {
        match value {
            "anchor" => AnchorMode::Anchor,
            "prefix" => AnchorMode::Prefix,
            "suffix" => AnchorMode::Suffix,
            other => panic!("unknown anchor mode {other}"),
        }
    }

    fn parse_alleles(value: &Value) -> Option<Vec<i32>> {
        if value.is_null() {
            None
        } else {
            Some(
                value
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| v.as_i64().unwrap() as i32)
                    .collect(),
            )
        }
    }

    fn assert_close(actual: f64, expected: f64, ctx: &str) {
        let diff = (actual - expected).abs();
        let tol = 1e-9 * expected.abs().max(1.0);
        assert!(
            diff <= tol,
            "{ctx}: actual={actual} expected={expected} diff={diff} tol={tol}"
        );
    }

    fn parse_region(rg: &Value) -> RegionMeasurement {
        let spec = &rg["spec"];
        let region_spec = RegionSpec {
            idx: spec["idx"].as_u64().unwrap() as usize,
            start: spec["start"].as_u64().unwrap() as usize,
            end: spec["end"].as_u64().unwrap() as usize,
            span: spec["span"].as_u64().unwrap() as usize,
            motifs: spec["motifs"].as_str().unwrap().to_string(),
            unit: spec["unit"].as_u64().unwrap() as usize,
            left_anchor: spec["left_anchor"].as_str().unwrap().to_string(),
            right_anchor: spec["right_anchor"].as_str().unwrap().to_string(),
            left_mode: parse_anchor_mode(spec["left_mode"].as_str().unwrap()),
            right_mode: parse_anchor_mode(spec["right_mode"].as_str().unwrap()),
            pad_l: spec["pad_l"].as_u64().unwrap() as usize,
            pad_r: spec["pad_r"].as_u64().unwrap() as usize,
            l_start_t: spec["l_start_t"].as_u64().unwrap() as usize,
            r_start_t: spec["r_start_t"].as_u64().unwrap() as usize,
        };
        RegionMeasurement {
            spec: region_spec,
            k_left: rg["k_left"].as_i64().unwrap() as i32,
            k_right: rg["k_right"].as_i64().unwrap() as i32,
            counts_adj: parse_counts_i32(&rg["counts_adj"]),
            counts_ext: parse_counts_i32(&rg["counts_ext"]),
            counts_raw: parse_counts_i32(&rg["counts_raw"]),
            counts: parse_counts_i32(&rg["counts"]),
            n_missing: rg["n_missing"].as_u64().unwrap(),
        }
    }

    fn parse_rec(rec: &Value) -> LocusMeasurement {
        let mut regions = Vec::new();
        if let Some(arr) = rec["regions"].as_array() {
            for rg in arr {
                regions.push(parse_region(rg));
            }
        }
        let mut vec_counts = BTreeMap::new();
        if let Some(arr) = rec["vec_counts"].as_array() {
            for entry in arr {
                let key: Vec<i32> = entry["vec"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| v.as_i64().unwrap() as i32)
                    .collect();
                vec_counts.insert(key, entry["count"].as_u64().unwrap());
            }
        }
        LocusMeasurement {
            barcode: rec["barcode"].as_str().unwrap().to_string(),
            primer: rec["primer"].as_str().unwrap().to_string(),
            n_reads: rec["n_reads"].as_u64().unwrap(),
            template_len: rec["template_len"].as_u64().unwrap() as usize,
            raw_len_counts: parse_counts_usize(&rec["raw_len_counts"]),
            regions,
            vec_counts,
        }
    }

    #[test]
    fn region_cases_match_python_golden() {
        let bank = GenericBank::embedded();
        let opts = GenotypeOpts::default();
        let data = parse_json("genotype_region_cases.json");
        let cases = data.as_array().unwrap();
        assert!(!cases.is_empty());

        for case in cases {
            let name = case["name"].as_str().unwrap();
            let counts = parse_counts_i32(&case["counts"]);
            let unit = case["unit"].as_u64().unwrap() as usize;
            let span = case["span"].as_u64().unwrap() as usize;
            let rc = call_region(&counts, unit, span, &bank, &opts);
            let exp = &case["expected"];

            assert_eq!(rc.region_idx, 0, "{name}: region_idx");
            assert_eq!(rc.motifs, "", "{name}: motifs");
            assert_eq!(rc.unit, unit, "{name}: unit");
            assert_eq!(
                rc.alleles,
                parse_alleles(&exp["alleles"]),
                "{name}: alleles"
            );
            assert_eq!(
                rc.zygosity,
                parse_zygosity(exp["zygosity"].as_str().unwrap()),
                "{name}: zygosity"
            );
            assert_eq!(rc.n, exp["n"].as_u64().unwrap(), "{name}: n");
            assert_eq!(
                rc.best_hom,
                exp["best_hom"].as_i64().unwrap() as i32,
                "{name}: best_hom"
            );
            let bh = exp["best_het"].as_array().unwrap();
            assert_eq!(
                rc.best_het,
                [
                    bh[0].as_i64().unwrap() as i32,
                    bh[1].as_i64().unwrap() as i32
                ],
                "{name}: best_het"
            );

            let mut exp_resp = BTreeMap::new();
            for entry in exp["resp"].as_array().unwrap() {
                let entry = entry.as_array().unwrap();
                exp_resp.insert(
                    entry[0].as_i64().unwrap() as i32,
                    entry[1].as_u64().unwrap() as u8,
                );
            }
            assert_eq!(rc.resp, exp_resp, "{name}: resp");

            let exp_cand = if exp["cand_range"].is_null() {
                None
            } else {
                let cr = exp["cand_range"].as_array().unwrap();
                Some([
                    cr[0].as_i64().unwrap() as i32,
                    cr[1].as_i64().unwrap() as i32,
                ])
            };
            assert_eq!(rc.cand_range, exp_cand, "{name}: cand_range");

            assert_close(
                rc.hom_ll,
                exp["hom_ll"].as_f64().unwrap(),
                &format!("{name}: hom_ll"),
            );
            assert_close(
                rc.het_ll,
                exp["het_ll"].as_f64().unwrap(),
                &format!("{name}: het_ll"),
            );
            assert_close(rc.lr, exp["lr"].as_f64().unwrap(), &format!("{name}: lr"));
            assert_close(
                rc.minor_frac,
                exp["minor_frac"].as_f64().unwrap(),
                &format!("{name}: minor_frac"),
            );
            assert_close(
                rc.minor_reads,
                exp["minor_reads"].as_f64().unwrap(),
                &format!("{name}: minor_reads"),
            );
            assert_close(rc.w, exp["w"].as_f64().unwrap(), &format!("{name}: w"));
        }
    }

    #[test]
    fn empty_region_case_defaults() {
        let bank = GenericBank::embedded();
        let opts = GenotypeOpts::default();
        let data = parse_json("genotype_region_cases.json");
        let case = data
            .as_array()
            .unwrap()
            .iter()
            .find(|c| c["name"] == "empty_counts")
            .unwrap();
        let counts = parse_counts_i32(&case["counts"]);
        let rc = call_region(&counts, 3, 12, &bank, &opts);
        assert_eq!(rc.alleles, None);
        assert_eq!(rc.zygosity, Zygosity::NoCall);
        assert_eq!(rc.n, 0);
        assert_eq!(rc.hom_ll, 0.0);
        assert_eq!(rc.het_ll, 0.0);
        assert_eq!(rc.lr, 0.0);
        assert_eq!(rc.minor_frac, 0.0);
        assert_eq!(rc.minor_reads, 0.0);
        assert_eq!(rc.best_hom, 0);
        assert_eq!(rc.best_het, [0, 0]);
        assert_eq!(rc.w, 0.0);
        assert!(rc.resp.is_empty());
        assert_eq!(rc.cand_range, None);
    }

    #[test]
    fn locus_cases_match_python_golden() {
        let bank = GenericBank::embedded();
        let opts = GenotypeOpts::default();
        let data = parse_json("genotype_locus_cases.json");
        let cases = data.as_array().unwrap();
        assert!(!cases.is_empty());

        for case in cases {
            let name = case["name"].as_str().unwrap();
            let rec = parse_rec(&case["rec"]);
            let call = genotype_locus(&rec, &bank, &opts);
            let exp = &case["expected"];

            assert_eq!(call.barcode, rec.barcode, "{name}: barcode");
            assert_eq!(call.primer, rec.primer, "{name}: primer");
            assert_eq!(
                call.genotype,
                exp["genotype"].as_str().unwrap(),
                "{name}: genotype"
            );
            assert_eq!(
                call.zygosity,
                parse_zygosity(exp["zygosity"].as_str().unwrap()),
                "{name}: zygosity"
            );
            assert_eq!(
                call.alleles,
                parse_alleles(&exp["alleles"]),
                "{name}: alleles"
            );
            assert_eq!(
                call.region_summary,
                exp["region_summary"].as_str().unwrap(),
                "{name}: region_summary"
            );
            assert_eq!(
                call.phase_support,
                exp["phase_support"].as_u64().unwrap(),
                "{name}: phase_support"
            );
            assert_eq!(
                call.n_reads,
                exp["n_reads"].as_u64().unwrap(),
                "{name}: n_reads"
            );
            assert_eq!(
                call.n_regions,
                exp["n_regions"].as_u64().unwrap() as usize,
                "{name}: n_regions"
            );
            assert_eq!(
                call.template_len,
                exp["template_len"].as_u64().unwrap() as usize,
                "{name}: template_len"
            );
        }
    }

    #[test]
    fn write_calls_tsv_matches_golden_bytes() {
        let bank = GenericBank::embedded();
        let opts = GenotypeOpts::default();
        let data = parse_json("genotype_locus_cases.json");
        let mut recs = Vec::new();
        let mut calls = Vec::new();
        for case in data.as_array().unwrap() {
            let rec = parse_rec(&case["rec"]);
            let call = genotype_locus(&rec, &bank, &opts);
            recs.push(rec);
            calls.push(call);
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.tsv");
        write_calls_tsv(&path, &calls, &recs).unwrap();

        let actual = fs::read(&path).unwrap();
        let expected = fs::read(fixture_path("calls_expected.tsv")).unwrap();
        assert_eq!(
            String::from_utf8_lossy(&actual),
            String::from_utf8_lossy(&expected),
            "calls.tsv content mismatch"
        );
        assert_eq!(actual, expected, "calls.tsv byte mismatch");
    }

    fn empty_measurement(
        barcode: &str,
        primer: &str,
        n_reads: u64,
        template_len: usize,
        regions: Vec<RegionMeasurement>,
    ) -> LocusMeasurement {
        LocusMeasurement {
            barcode: barcode.to_string(),
            primer: primer.to_string(),
            n_reads,
            template_len,
            raw_len_counts: BTreeMap::new(),
            regions,
            vec_counts: BTreeMap::new(),
        }
    }

    fn dummy_region(idx: usize) -> RegionMeasurement {
        RegionMeasurement {
            spec: RegionSpec {
                idx,
                start: 0,
                end: 0,
                span: 0,
                motifs: String::new(),
                unit: 3,
                left_anchor: String::new(),
                right_anchor: String::new(),
                left_mode: AnchorMode::Anchor,
                right_mode: AnchorMode::Anchor,
                pad_l: 0,
                pad_r: 0,
                l_start_t: 0,
                r_start_t: 0,
            },
            k_left: 0,
            k_right: 0,
            counts_adj: BTreeMap::new(),
            counts_ext: BTreeMap::new(),
            counts_raw: BTreeMap::new(),
            counts: BTreeMap::new(),
            n_missing: 0,
        }
    }

    fn make_call(
        barcode: &str,
        primer: &str,
        genotype: &str,
        zygosity: Zygosity,
        region_summary: &str,
        phase_support: u64,
    ) -> LocusCall {
        LocusCall {
            barcode: barcode.to_string(),
            primer: primer.to_string(),
            genotype: genotype.to_string(),
            zygosity,
            alleles: None,
            region_summary: region_summary.to_string(),
            phase_support,
            n_reads: 999,
            n_regions: 99,
            template_len: 999,
        }
    }

    #[test]
    fn write_calls_tsv_sorts_and_uses_measurement_defaults() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.tsv");
        let calls = vec![
            make_call("Z", "P2", ".", Zygosity::NoCall, "", 0),
            make_call("A", "P1", "16", Zygosity::Hom, "R0:16:hom", 5),
            make_call("A", "P2", "16/18", Zygosity::Het, "R0:16/18:het", 0),
        ];
        let measurements = vec![
            empty_measurement("A", "P1", 7, 99, vec![dummy_region(0)]),
            empty_measurement("A", "P2", 3, 55, Vec::new()),
        ];
        write_calls_tsv(&path, &calls, &measurements).unwrap();
        let actual = fs::read_to_string(&path).unwrap();
        let expected = concat!(
            "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n",
            "A\tP1\t16\thom\tssr_region\t7\t1\t99\t5\tR0:16:hom\n",
            "A\tP2\t16/18\thet\tssr_region\t3\t0\t55\t0\tR0:16/18:het\n",
            "Z\tP2\t.\tno_call\tssr_region\t0\t0\t\t0\t\n",
        );
        assert_eq!(actual, expected);
    }

    #[test]
    fn write_calls_tsv_quotes_minimal_fields() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.tsv");
        let call = make_call("A", "P", "1", Zygosity::Hom, "x\ty\"z\nw\rv", 0);
        write_calls_tsv(&path, &[call], &[]).unwrap();
        let actual = fs::read_to_string(&path).unwrap();
        let expected = concat!(
            "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n",
            "A\tP\t1\thom\tssr_region\t0\t0\t\t0\t\"x\ty\"\"z\nw\rv\"\n",
        );
        assert_eq!(actual, expected);
    }

    #[test]
    fn trim_outliers_boundaries() {
        let empty: BTreeMap<i32, u64> = BTreeMap::new();
        assert_eq!(trim_outliers(&empty), empty);

        // Inclusive width boundary and median at the cumulative half point.
        let counts = BTreeMap::from([(0, 100u64), (120, 1), (121, 1)]);
        let expected = BTreeMap::from([(0, 100u64), (120, 1)]);
        assert_eq!(trim_outliers(&counts), expected);

        // Median determined by the first key where cumulative count crosses half.
        let counts = BTreeMap::from([(10, 5u64), (200, 5), (201, 5)]);
        let expected = BTreeMap::from([(200, 5u64), (201, 5)]);
        assert_eq!(trim_outliers(&counts), expected);

        // Half threshold uses float division: 3/2 = 1.5, so 1 < 1.5.
        let counts = BTreeMap::from([(0, 1u64), (300, 2)]);
        let expected = BTreeMap::from([(300, 2u64)]);
        assert_eq!(trim_outliers(&counts), expected);

        // Negative lengths use absolute distance to the median.
        let counts = BTreeMap::from([(-120, 1u64), (0, 100), (130, 1)]);
        let expected = BTreeMap::from([(-120, 1u64), (0, 100)]);
        assert_eq!(trim_outliers(&counts), expected);
    }

    fn mk_region_call(
        alleles: Option<Vec<i32>>,
        zygosity: Zygosity,
        resp: BTreeMap<i32, u8>,
    ) -> RegionCall {
        RegionCall {
            region_idx: 0,
            motifs: "ATx5".to_string(),
            unit: 2,
            alleles,
            zygosity,
            n: 0,
            hom_ll: 0.0,
            het_ll: 0.0,
            lr: 0.0,
            minor_frac: 0.0,
            minor_reads: 0.0,
            best_hom: 0,
            best_het: [0, 0],
            w: 0.0,
            resp,
            cand_range: None,
        }
    }

    #[test]
    fn merge_regions_tie_prefers_lowest_mask() {
        let opts = GenotypeOpts::default();
        let region_calls = vec![
            mk_region_call(Some(vec![10, 12]), Zygosity::Het, BTreeMap::new()),
            mk_region_call(Some(vec![20, 24]), Zygosity::Het, BTreeMap::new()),
        ];
        // mask 0 -> r1=(0,0), r2=(1,1): 6 + 0 = 6
        // mask 1 -> r1=(0,1), r2=(1,0): 4 + 2 = 6 (tie; first mask must win)
        let vec_counts = BTreeMap::from([
            (vec![10, 20], 6u64),
            (vec![10, 24], 4u64),
            (vec![12, 20], 2u64),
        ]);
        let merged = merge_regions(&region_calls, &vec_counts, &opts);
        assert_eq!(merged.genotype, "30/36");
        assert_eq!(merged.zygosity, Zygosity::Het);
        assert_eq!(merged.alleles, Some(vec![30, 36]));
        assert_eq!(merged.phase_support, 6);
    }

    #[test]
    fn merge_regions_uses_resp_then_allele_fallback() {
        let opts = GenotypeOpts::default();
        let rc0 = mk_region_call(
            Some(vec![10, 12]),
            Zygosity::Het,
            BTreeMap::from([(10, 0), (12, 1)]),
        );
        let rc1 = mk_region_call(Some(vec![20, 24]), Zygosity::Het, BTreeMap::new());
        let vec_counts = BTreeMap::from([
            (vec![10, 20], 7u64),
            (vec![12, 24], 3u64),
            (vec![12, 21], 50u64), // invalid allele for region 1
            (vec![10], 50u64),     // wrong vector length
        ]);
        let merged = merge_regions(&[rc0, rc1], &vec_counts, &opts);
        assert_eq!(merged.genotype, "30/36");
        assert_eq!(merged.zygosity, Zygosity::Het);
        assert_eq!(merged.alleles, Some(vec![30, 36]));
        assert_eq!(merged.phase_support, 10);
        assert_eq!(
            merged.region_summary,
            "R0:10/12:het:unit=AT;R1:20/24:het:unit=AT"
        );
    }
}

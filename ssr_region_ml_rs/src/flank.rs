//! Per-amplicon SSR flank discovery (`prod_v4t_d7`) and flank TSV export.
//!
//! The `prod_v4t_d7` implementation is a pure-Rust port of the validated
//! Python `cluster_consensus` algorithm (exact length clusters -> majority
//! consensus -> hp_tr_finder -> coordinate mapping/merging -> read-level
//! validation).  All work for one `(barcode, primer)` amplicon is isolated
//! inside `discover_prod_v4t_d7`; no information crosses amplicons.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use rsedlib::edlib_align;
use rsedlib::param::{AlignMode, AlignTask, CigarFmt, EdlibAlignParam};

use crate::model::{AnchorMode, LocusMeasurement, RegionMeasurement, RegionSpec, SsrHit};
use crate::ssr;

pub const FLANK_COLUMNS: [&str; 37] = [
    "barcode",
    "primer",
    "region_id",
    "left_flank",
    "right_flank",
    "support",
    "support_frac",
    "unit",
    "motif",
    "n_reads",
    "anchor_support_reads",
    "anchor_frac",
    "repeat_support_reads",
    "repeat_frac",
    "max_inter_purity",
    "cluster_support",
    "cluster_reads",
    "cluster_frac",
    "n_instances",
    "n_reliable_instances",
    "mode_detected",
    "ref_detected",
    "is_hard_candidate",
    "flank_source",
    "flank_len_l",
    "flank_len_r",
    "homology_ok",
    "homology_l",
    "homology_r",
    "locus_ms",
    "locus_me",
    "locus_lo",
    "locus_hi",
    "max_span",
    "rep_span",
    "span",
    "motif_norms",
];

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlankRow {
    pub barcode: String,
    pub primer: String,
    pub region_id: String,
    pub left_flank: String,
    pub right_flank: String,
    pub support: String,
    pub support_frac: String,
    pub unit: String,
    pub motif: String,
    pub n_reads: String,
    pub anchor_support_reads: String,
    pub anchor_frac: String,
    pub repeat_support_reads: String,
    pub repeat_frac: String,
    pub max_inter_purity: String,
    pub cluster_support: String,
    pub cluster_reads: String,
    pub cluster_frac: String,
    pub n_instances: String,
    pub n_reliable_instances: String,
    pub mode_detected: String,
    pub ref_detected: String,
    pub is_hard_candidate: String,
    pub flank_source: String,
    pub flank_len_l: String,
    pub flank_len_r: String,
    pub homology_ok: String,
    pub homology_l: String,
    pub homology_r: String,
    pub locus_ms: String,
    pub locus_me: String,
    pub locus_lo: String,
    pub locus_hi: String,
    pub max_span: String,
    pub rep_span: String,
    pub span: String,
    pub motif_norms: String,
}

impl FlankRow {
    pub fn blank(barcode: &str, primer: &str) -> Self {
        Self {
            barcode: barcode.to_string(),
            primer: primer.to_string(),
            region_id: String::new(),
            left_flank: String::new(),
            right_flank: String::new(),
            support: String::new(),
            support_frac: String::new(),
            unit: String::new(),
            motif: String::new(),
            n_reads: String::new(),
            anchor_support_reads: String::new(),
            anchor_frac: String::new(),
            repeat_support_reads: String::new(),
            repeat_frac: String::new(),
            max_inter_purity: String::new(),
            cluster_support: String::new(),
            cluster_reads: String::new(),
            cluster_frac: String::new(),
            n_instances: String::new(),
            n_reliable_instances: String::new(),
            mode_detected: String::new(),
            ref_detected: String::new(),
            is_hard_candidate: String::new(),
            flank_source: String::new(),
            flank_len_l: String::new(),
            flank_len_r: String::new(),
            homology_ok: String::new(),
            homology_l: String::new(),
            homology_r: String::new(),
            locus_ms: String::new(),
            locus_me: String::new(),
            locus_lo: String::new(),
            locus_hi: String::new(),
            max_span: String::new(),
            rep_span: String::new(),
            span: String::new(),
            motif_norms: String::new(),
        }
    }

    pub fn fields(&self) -> [&str; 37] {
        [
            &self.barcode,
            &self.primer,
            &self.region_id,
            &self.left_flank,
            &self.right_flank,
            &self.support,
            &self.support_frac,
            &self.unit,
            &self.motif,
            &self.n_reads,
            &self.anchor_support_reads,
            &self.anchor_frac,
            &self.repeat_support_reads,
            &self.repeat_frac,
            &self.max_inter_purity,
            &self.cluster_support,
            &self.cluster_reads,
            &self.cluster_frac,
            &self.n_instances,
            &self.n_reliable_instances,
            &self.mode_detected,
            &self.ref_detected,
            &self.is_hard_candidate,
            &self.flank_source,
            &self.flank_len_l,
            &self.flank_len_r,
            &self.homology_ok,
            &self.homology_l,
            &self.homology_r,
            &self.locus_ms,
            &self.locus_me,
            &self.locus_lo,
            &self.locus_hi,
            &self.max_span,
            &self.rep_span,
            &self.span,
            &self.motif_norms,
        ]
    }
}

fn tsv_escape(field: &str) -> String {
    if field
        .bytes()
        .any(|b| matches!(b, b'\t' | b'"' | b'\r' | b'\n'))
    {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

pub fn write_flanks_tsv(path: &Path, rows: &[FlankRow]) -> Result<()> {
    let mut sorted: Vec<&FlankRow> = rows.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str(), a.region_id.as_str()).cmp(&(
            b.barcode.as_str(),
            b.primer.as_str(),
            b.region_id.as_str(),
        ))
    });
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    let header = FLANK_COLUMNS
        .iter()
        .map(|s| tsv_escape(s))
        .collect::<Vec<_>>()
        .join("\t");
    writeln!(w, "{header}").with_context(|| format!("write {}", path.display()))?;
    for row in sorted {
        let line = row
            .fields()
            .iter()
            .map(|s| tsv_escape(s))
            .collect::<Vec<_>>()
            .join("\t");
        writeln!(w, "{line}").with_context(|| format!("write {}", path.display()))?;
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))?;
    Ok(())
}

/// Build `mode` flanks from an existing template + measurement region specs.
pub fn mode_flanks_from_measurement(
    barcode: &str,
    primer: &str,
    template: &str,
    measurement: &LocusMeasurement,
) -> Vec<FlankRow> {
    let mut rows = Vec::new();
    for rg in &measurement.regions {
        let st = rg.spec.start;
        let en = rg.spec.end;
        if !(st < en && en <= template.len()) {
            continue;
        }
        let lstart = st.saturating_sub(25);
        let rend = (en + 25).min(template.len());
        let left = template.get(lstart..st).unwrap_or("");
        let right = template.get(en..rend).unwrap_or("");
        if left.len() < 8 || right.len() < 8 {
            continue;
        }
        let mut row = FlankRow::blank(barcode, primer);
        row.region_id = format!("{}_r{}", primer, rg.spec.idx);
        row.left_flank = left.to_string();
        row.right_flank = right.to_string();
        row.span = rg.spec.span.to_string();
        row.unit = rg.spec.unit.to_string();
        row.motif = rg.spec.motifs.clone();
        row.n_reads = measurement.n_reads.to_string();
        rows.push(row);
    }
    rows
}

// ---------------------------------------------------------------------------
// prod_v4t_d7 algorithm
// ---------------------------------------------------------------------------

const MIN_SSR_LEN: usize = 6;
const HIT_MERGE_GAP: usize = 12;
const LOCUS_MERGE_GAP: usize = 12;
const MIN_CLUSTER_READS: usize = 3;
const MAX_CLUSTERS: usize = 12;
const FLANK_LEN: usize = 25;
const MIN_FLANK_LEN: usize = 8;
const REF_FRAC: f64 = 0.15;
const REF_MIN_READS: usize = 5;
const REF_MIN_LEN_DELTA: usize = 7;
const RELIABLE_MIN_READS: usize = 5;
const RELIABLE_MIN_FRAC: f64 = 0.02;
const VALIDATION_ANCHOR_LEN: usize = 12;
const REPEAT_PURITY_MIN: f64 = 0.75;
const REPEAT_TOP_INTERS: usize = 12;

// measurement parameters matching run_e2e.py defaults
const MEASURE_ANCHOR_LEN: usize = 24;
const MEASURE_MIN_ANCHOR: usize = 8;
const MEASURE_PAD: usize = 6;
const MEASURE_K_FRAC: f64 = 0.25;
const MEASURE_MAX_REGION_LEN: i64 = 1500;

#[derive(Clone, Debug)]
struct Cluster {
    length: usize,
    n_group: usize,
    is_mode: bool,
    consensus: String,
    is_ref: bool,
    is_coord_ref: bool,
}

#[derive(Clone, Debug)]
struct Reg {
    start: usize,
    end: usize,
    span: usize,
    unit: usize,
    motifs: String,
    motif_norms: Vec<String>,
}

#[derive(Clone, Debug)]
struct Instance {
    cidx: usize,
    qseq: String,
    start: usize,
    end: usize,
    span: usize,
    unit: usize,
    motifs: String,
    motif_norms: Vec<String>,
    ms: usize,
    me: usize,
    n_group: usize,
    is_mode: bool,
    is_ref: bool,
    reliable: bool,
    cluster_frac: f64,
}

#[derive(Clone, Debug)]
struct Locus {
    seed_ms: usize,
    seed_me: usize,
    lo: usize,
    hi: usize,
    instances: Vec<Instance>,
}

#[derive(Clone, Debug)]
struct Accepted {
    region_id: String,
    left_flank: String,
    right_flank: String,
    span: usize,
    unit: usize,
    motif: String,
    row: FlankRow,
}

fn max_first_by<T, K: Ord, F: Fn(&T) -> K>(items: &[T], key: F) -> Option<&T> {
    let mut best: Option<&T> = None;
    let mut best_key: Option<K> = None;
    for item in items {
        let k = key(item);
        let better = match &best_key {
            None => true,
            Some(bk) => k > *bk,
        };
        if better {
            best = Some(item);
            best_key = Some(k);
        }
    }
    best
}

fn consensus_of(seqs: &[String]) -> String {
    if seqs.is_empty() {
        return String::new();
    }
    let min_len = seqs.iter().map(|s| s.len()).min().unwrap_or(0);
    let order = b"ACGTN";
    let mut out = Vec::with_capacity(min_len);
    for col in 0..min_len {
        let mut seen: Vec<(u8, usize)> = Vec::new();
        let mut ok = true;
        for s in seqs {
            let Some(&b) = s.as_bytes().get(col) else {
                ok = false;
                break;
            };
            if let Some(slot) = seen.iter_mut().find(|(c, _)| *c == b) {
                slot.1 += 1;
            } else {
                seen.push((b, 1));
            }
        }
        if !ok || seen.is_empty() {
            break;
        }
        let mut best_b = seen[0].0;
        let mut best_c = seen[0].1;
        let mut best_pri = -(order.iter().position(|&x| x == best_b).unwrap_or(9) as i32);
        for &(b, c) in seen.iter().skip(1) {
            let pri = -(order.iter().position(|&x| x == b).unwrap_or(9) as i32);
            if (c, pri) > (best_c, best_pri) {
                best_b = b;
                best_c = c;
                best_pri = pri;
            }
        }
        out.push(best_b);
    }
    String::from_utf8(out).unwrap_or_default()
}

fn pick_v4_template_len(reads: &[String]) -> usize {
    if reads.is_empty() {
        return 0;
    }
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for s in reads {
        *counts.entry(s.as_str()).or_insert(0) += 1;
    }
    let maxc = counts.values().copied().max().unwrap_or(0) as f64;
    let thr = (REF_MIN_READS as f64).max(REF_FRAC * maxc);
    let mut best: Option<&str> = None;
    for (&seq, &count) in &counts {
        if (count as f64) >= thr {
            consider_longest_lex(&mut best, seq);
        }
    }
    if best.is_none() {
        for (&seq, &count) in &counts {
            if count as f64 == maxc {
                consider_longest_lex(&mut best, seq);
            }
        }
    }
    best.map(|s| s.len()).unwrap_or(0)
}

fn consider_longest_lex<'a>(best: &mut Option<&'a str>, cand: &'a str) {
    let better = match best {
        None => true,
        Some(cur) => {
            let cl = cand.chars().count();
            let ul = cur.chars().count();
            cl > ul || (cl == ul && cand < *cur)
        }
    };
    if better {
        *best = Some(cand);
    }
}

fn cluster_reads_exact(reads: &[String]) -> (usize, Vec<Cluster>) {
    let mut all_lc: BTreeMap<usize, usize> = BTreeMap::new();
    for s in reads {
        if !s.is_empty() {
            *all_lc.entry(s.len()).or_insert(0) += 1;
        }
    }
    let Some((&mode_len, _)) = all_lc.iter().max_by(|a, b| {
        // largest count, tie smallest length
        a.1.cmp(b.1).then_with(|| b.0.cmp(a.0))
    }) else {
        return (0, Vec::new());
    };
    let lo = 0.5 * mode_len as f64;
    let hi = 1.5 * mode_len as f64;
    let band: Vec<&String> = reads
        .iter()
        .filter(|s| {
            if s.is_empty() {
                return false;
            }
            let l = s.len() as f64;
            lo <= l && l <= hi
        })
        .collect();
    if band.is_empty() {
        return (mode_len, Vec::new());
    }
    let mut lc: BTreeMap<usize, usize> = BTreeMap::new();
    for s in &band {
        *lc.entry(s.len()).or_insert(0) += 1;
    }
    let mut cand: Vec<usize> = lc
        .iter()
        .filter(|(_, &c)| c >= MIN_CLUSTER_READS)
        .map(|(&l, _)| l)
        .collect();
    cand.sort_by(|a, b| lc[b].cmp(&lc[a]).then_with(|| a.cmp(b)));
    cand.truncate(MAX_CLUSTERS);
    if !cand.contains(&mode_len) {
        cand.push(mode_len);
    }
    let mut clusters: Vec<Cluster> = Vec::new();
    for l in cand {
        let ss: Vec<String> = band
            .iter()
            .filter(|s| s.len() == l)
            .map(|s| (*s).clone())
            .collect();
        if ss.is_empty() {
            continue;
        }
        clusters.push(Cluster {
            length: l,
            n_group: ss.len(),
            is_mode: l == mode_len,
            consensus: consensus_of(&ss),
            is_ref: false,
            is_coord_ref: false,
        });
    }
    clusters.sort_by(|a, b| {
        b.n_group
            .cmp(&a.n_group)
            .then_with(|| a.length.cmp(&b.length))
    });
    if !clusters.iter().any(|c| c.is_mode) {
        if let Some(ss) = band.iter().find(|s| s.len() == mode_len) {
            let seqs: Vec<String> = band
                .iter()
                .filter(|s| s.len() == mode_len)
                .map(|s| (*s).clone())
                .collect();
            clusters.insert(
                0,
                Cluster {
                    length: mode_len,
                    n_group: seqs.len(),
                    is_mode: true,
                    consensus: consensus_of(&seqs),
                    is_ref: false,
                    is_coord_ref: false,
                },
            );
            let _ = ss;
        }
    }
    (mode_len, clusters)
}

fn choose_ref_cluster(clusters: &[Cluster], v4_template_len: usize) -> usize {
    if clusters.is_empty() {
        return 0;
    }
    let mode_idx = clusters.iter().position(|c| c.is_mode).unwrap_or(0);
    let mut chosen: Option<usize> = None;
    if v4_template_len > 0 {
        let cands: Vec<usize> = clusters
            .iter()
            .enumerate()
            .filter(|(_, c)| c.length == v4_template_len)
            .map(|(i, _)| i)
            .collect();
        if !cands.is_empty() {
            let mut best = cands[0];
            for &i in cands.iter().skip(1) {
                let a = &clusters[i];
                let b = &clusters[best];
                if (a.n_group > b.n_group) || (a.n_group == b.n_group && a.consensus < b.consensus)
                {
                    best = i;
                }
            }
            chosen = Some(best);
        }
    }
    let chosen = chosen.unwrap_or_else(|| {
        let maxg = clusters.iter().map(|c| c.n_group).max().unwrap_or(0) as f64;
        let thr = (REF_MIN_READS as f64).max(REF_FRAC * maxg);
        let mut cands: Vec<usize> = clusters
            .iter()
            .enumerate()
            .filter(|(_, c)| c.n_group as f64 >= thr)
            .map(|(i, _)| i)
            .collect();
        if cands.is_empty() {
            cands = (0..clusters.len()).collect();
        }
        let mut best = cands[0];
        for &i in cands.iter().skip(1) {
            let a = &clusters[i];
            let b = &clusters[best];
            let key_a = (usize::MAX - a.length, usize::MAX - a.n_group);
            let key_b = (usize::MAX - b.length, usize::MAX - b.n_group);
            if key_a < key_b || (key_a == key_b && a.consensus < b.consensus) {
                best = i;
            }
        }
        best
    });
    if (clusters[chosen].length as i64 - clusters[mode_idx].length as i64)
        < REF_MIN_LEN_DELTA as i64
    {
        mode_idx
    } else {
        chosen
    }
}

fn norm_motif(m: &str) -> String {
    if m.is_empty() {
        return String::new();
    }
    let bytes = m.as_bytes();
    let mut best: Option<Vec<u8>> = None;
    for i in 0..bytes.len() {
        let mut rot = Vec::with_capacity(bytes.len());
        rot.extend_from_slice(&bytes[i..]);
        rot.extend_from_slice(&bytes[..i]);
        if best.as_ref().is_none_or(|b| rot < *b) {
            best = Some(rot);
        }
    }
    String::from_utf8(best.unwrap_or_default()).unwrap_or_default()
}

#[derive(Clone, Debug)]
struct RawHit {
    start: usize,
    end: usize,
    unit: usize,
    reps: usize,
    motif: String,
    motif_norm: String,
}

fn parse_regions_from_hits(hits: &[SsrHit], min_ssr_len: usize, merge_gap: usize) -> Vec<Reg> {
    let mut raw: Vec<RawHit> = hits
        .iter()
        .filter(|h| h.reps * h.unit >= min_ssr_len)
        .map(|h| RawHit {
            start: h.start,
            end: h.end,
            unit: h.unit,
            reps: h.reps,
            motif: h.motif.clone(),
            motif_norm: norm_motif(&h.motif),
        })
        .collect();
    if raw.is_empty() {
        return Vec::new();
    }
    raw.sort_by(|a, b| {
        a.unit
            .cmp(&b.unit)
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| b.reps.cmp(&a.reps))
    });
    let mut merged: Vec<RawHit> = Vec::new();
    for r in raw {
        if merged
            .iter()
            .any(|m| m.unit == r.unit && m.start <= r.start && r.end <= m.end)
        {
            continue;
        }
        merged.push(r);
    }
    merged.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then_with(|| b.end.cmp(&a.end))
            .then_with(|| a.unit.cmp(&b.unit))
    });
    let mut groups: Vec<Vec<RawHit>> = Vec::new();
    let mut cur: Vec<RawHit> = vec![merged[0].clone()];
    let mut cur_e = merged[0].end;
    for r in merged.into_iter().skip(1) {
        if r.start <= cur_e + merge_gap {
            cur_e = cur_e.max(r.end);
            cur.push(r);
        } else {
            groups.push(cur);
            let re = r.end;
            cur = vec![r];
            cur_e = re;
        }
    }
    groups.push(cur);
    let mut regs = Vec::with_capacity(groups.len());
    for g in groups {
        let s = g.iter().map(|r| r.start).min().unwrap_or(0);
        let e = g.iter().map(|r| r.end).max().unwrap_or(0);
        let unit = g.iter().map(|r| r.unit).min().unwrap_or(0);
        let mut motifs: BTreeSet<String> = BTreeSet::new();
        let mut norms: BTreeSet<String> = BTreeSet::new();
        for r in &g {
            motifs.insert(format!("{}x{}", r.motif, r.reps));
            norms.insert(r.motif_norm.clone());
        }
        regs.push(Reg {
            start: s,
            end: e,
            span: e.saturating_sub(s),
            unit,
            motifs: motifs.into_iter().collect::<Vec<_>>().join(";"),
            motif_norms: norms.into_iter().collect(),
        });
    }
    regs
}

fn global_path_cigar(query: &str, target: &str) -> Result<String> {
    let mut param = EdlibAlignParam::new(-1, AlignMode::Global, AlignTask::Path);
    param.set_cigar_fmt(CigarFmt::Extended);
    let res = edlib_align(query.as_bytes(), target.as_bytes(), &param)
        .map_err(|e| anyhow::anyhow!("edlib alignment failed: {e}"))?;
    if res.edit_distance < 0 {
        anyhow::bail!("edlib global alignment failed");
    }
    Ok(res.cigar.unwrap_or_default())
}

fn boundary_maps(cigar: &str, qlen: usize, tlen: usize) -> (Vec<usize>, Vec<usize>) {
    let mut q2t: Vec<Option<usize>> = vec![None; qlen + 1];
    let mut t2q: Vec<Option<usize>> = vec![None; tlen + 1];
    let mut q = 0usize;
    let mut t = 0usize;
    q2t[0] = Some(0);
    t2q[0] = Some(0);
    let bytes = cigar.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == start || i >= bytes.len() {
            break;
        }
        let n: usize = cigar[start..i].parse().unwrap_or(0);
        let op = bytes[i] as char;
        i += 1;
        match op {
            '=' | 'X' | 'M' => {
                for _ in 0..n {
                    if q < qlen {
                        q += 1;
                    }
                    if t < tlen {
                        t += 1;
                    }
                    if q <= qlen {
                        q2t[q] = Some(t);
                    }
                    if t <= tlen {
                        t2q[t] = Some(q);
                    }
                }
            }
            'I' => {
                for _ in 0..n {
                    if q < qlen {
                        q += 1;
                    }
                    if q <= qlen {
                        q2t[q] = Some(t);
                    }
                }
            }
            'D' => {
                for _ in 0..n {
                    if t < tlen {
                        t += 1;
                    }
                    if t <= tlen {
                        t2q[t] = Some(q);
                    }
                }
            }
            _ => {}
        }
    }
    let mut last = 0usize;
    for v in &mut q2t {
        match *v {
            Some(x) => last = x,
            None => *v = Some(last),
        }
    }
    let mut last = 0usize;
    for v in &mut t2q {
        match *v {
            Some(x) => last = x,
            None => *v = Some(last),
        }
    }
    (
        q2t.into_iter().map(|x| x.unwrap_or(0)).collect(),
        t2q.into_iter().map(|x| x.unwrap_or(0)).collect(),
    )
}

fn best_global_match(seq: &str, target: &str, min_pos: usize) -> (Option<usize>, f64) {
    if target.is_empty() || seq.len() < target.len() {
        return (None, 0.0);
    }
    let l = target.len();
    let hi = seq.len() - l;
    let lo = min_pos;
    if hi < lo {
        return (None, 0.0);
    }
    let mut best_p: Option<usize> = None;
    let mut best_id = -1.0f64;
    let sb = seq.as_bytes();
    let tb = target.as_bytes();
    for p in lo..=hi {
        let mut diff = 0usize;
        for k in 0..l {
            if sb[p + k] != tb[k] {
                diff += 1;
            }
        }
        let ident = 1.0 - diff as f64 / l as f64;
        if ident > best_id {
            best_id = ident;
            best_p = Some(p);
            if ident == 1.0 {
                break;
            }
        }
    }
    (best_p, if best_p.is_some() { best_id } else { 0.0 })
}

fn tandem_repeat_purity(seq: &str) -> (f64, Option<String>, usize) {
    let l = seq.len();
    if l < 6 {
        return (0.0, None, 0);
    }
    let mut best: (f64, Option<String>, usize) = (0.0, None, 0);
    for k in 2usize..=6 {
        if l < 2 * k {
            continue;
        }
        let mut kmers: Vec<(&str, usize)> = Vec::new();
        for i in 0..=(l - k) {
            let sub = &seq[i..i + k];
            if let Some(slot) = kmers.iter_mut().find(|(m, _)| *m == sub) {
                slot.1 += 1;
            } else {
                kmers.push((sub, 1));
            }
        }
        let mut motif = kmers[0].0;
        let mut best_count = kmers[0].1;
        for &(m, c) in kmers.iter().skip(1) {
            if c > best_count {
                best_count = c;
                motif = m;
            }
        }
        let Some(o) = seq.find(motif) else {
            continue;
        };
        let mr = motif.as_bytes();
        let mut tgt = Vec::with_capacity(l);
        for i in 0..l {
            let idx = ((i as isize - o as isize).rem_euclid(k as isize)) as usize;
            tgt.push(mr[idx]);
        }
        let param = EdlibAlignParam::new(-1, AlignMode::Global, AlignTask::Distance);
        let Ok(res) = edlib_align(seq.as_bytes(), &tgt, &param) else {
            continue;
        };
        if res.edit_distance < 0 {
            continue;
        }
        let p = 1.0 - res.edit_distance as f64 / l as f64;
        if p > best.0 {
            best = (p, Some(motif.to_string()), k);
        }
    }
    best
}

fn scan_reads(reads: &[String], la: &str, ra: &str) -> (usize, Vec<(String, usize)>) {
    if la.is_empty() || ra.is_empty() {
        return (0, Vec::new());
    }
    let mut n = 0usize;
    let mut inters: Vec<(String, usize)> = Vec::new();
    for s in reads {
        let Some(pos) = s.find(la) else {
            continue;
        };
        let lend = pos + la.len();
        if s.len().saturating_sub(lend) < ra.len() {
            continue;
        }
        let Some(rel) = s[lend..].find(ra) else {
            continue;
        };
        let rstart = lend + rel;
        n += 1;
        let inter = &s[lend..rstart];
        if let Some(slot) = inters.iter_mut().find(|(k, _)| k == inter) {
            slot.1 += 1;
        } else {
            inters.push((inter.to_string(), 1));
        }
    }
    (n, inters)
}

fn repeat_support_of(
    inters: &[(String, usize)],
    min_len: usize,
    purity_min: f64,
    top_k: usize,
) -> (usize, f64, String) {
    let mut items: Vec<&(String, usize)> = inters.iter().collect();
    items.sort_by(|a, b| b.1.cmp(&a.1));
    items.truncate(top_k.max(1));
    let mut best_pur = 0.0f64;
    let mut best_inter = String::new();
    let mut rep_sup = 0usize;
    for (it, cnt) in items {
        if it.len() < MIN_SSR_LEN {
            continue;
        }
        let (pur, _motif, _k) = tandem_repeat_purity(it);
        if pur > best_pur {
            best_pur = pur;
            best_inter = it.clone();
        }
        if it.len() >= min_len && pur >= purity_min {
            rep_sup += *cnt;
        }
    }
    (rep_sup, best_pur, best_inter)
}

fn validation_thresholds(
    n_reads: usize,
    mode_present: bool,
) -> (Option<usize>, Option<f64>, Option<usize>, Option<f64>) {
    let n = n_reads.max(1);
    let one_pct = |frac: f64| -> (usize, f64) {
        if n < 20 {
            (((0.3 * n as f64).ceil() as usize).max(1), 0.0)
        } else {
            (((frac * n as f64).ceil() as usize).max(3), frac)
        }
    };
    if mode_present {
        let mn = ((0.05 * n as f64).ceil() as usize).clamp(1, 5);
        (Some(mn), Some(0.05), None, None)
    } else {
        let (rs, rf) = one_pct(0.01);
        (None, None, Some(rs), Some(rf))
    }
}

fn passes_validation(
    n_reads: usize,
    ref_detected: bool,
    anchor_support_reads: usize,
    anchor_frac: f64,
    repeat_support_reads: usize,
    repeat_frac: f64,
) -> bool {
    let (a_sup, a_frac, r_sup, r_frac) = validation_thresholds(n_reads, ref_detected);
    if let Some(min_sup) = a_sup {
        if anchor_support_reads < min_sup {
            return false;
        }
        if let Some(min_frac) = a_frac {
            if anchor_frac < min_frac {
                return false;
            }
        }
    }
    if let Some(min_sup) = r_sup {
        if repeat_support_reads < min_sup {
            return false;
        }
        if let Some(min_frac) = r_frac {
            if repeat_frac < min_frac {
                return false;
            }
        }
    }
    true
}

fn k_for_anchor(anchor_len: usize) -> i32 {
    ((MEASURE_K_FRAC * anchor_len as f64).round_ties_even() as i32).max(1)
}

fn measure_from_flanks(
    seqs: &[String],
    barcode: &str,
    primer: &str,
    accepted: &[Accepted],
) -> LocusMeasurement {
    let mut raw_len_counts: BTreeMap<usize, u64> = BTreeMap::new();
    for s in seqs {
        *raw_len_counts.entry(s.len()).or_insert(0) += 1;
    }
    let mut out = LocusMeasurement {
        barcode: barcode.to_string(),
        primer: primer.to_string(),
        n_reads: seqs.len() as u64,
        template_len: 0,
        raw_len_counts,
        regions: Vec::new(),
        vec_counts: BTreeMap::new(),
    };
    if seqs.is_empty() {
        return out;
    }
    // Python run_e2e sorts candidate rows by (region_id, left_flank, right_flank)
    let mut rows: Vec<&Accepted> = accepted.iter().collect();
    rows.sort_by(|a, b| {
        (
            a.region_id.as_str(),
            a.left_flank.as_str(),
            a.right_flank.as_str(),
        )
            .cmp(&(
                b.region_id.as_str(),
                b.left_flank.as_str(),
                b.right_flank.as_str(),
            ))
    });
    struct Active {
        spec: RegionSpec,
        k_left: i32,
        k_right: i32,
        counts_adj: BTreeMap<i32, u64>,
        counts_ext: BTreeMap<i32, u64>,
        counts_raw: BTreeMap<i32, u64>,
        counts: BTreeMap<i32, u64>,
        n_missing: u64,
    }
    let mut active: Vec<Active> = Vec::new();
    for row in rows {
        let lf = row.left_flank.as_str();
        let rf = row.right_flank.as_str();
        if lf.len() < MEASURE_MIN_ANCHOR || rf.len() < MEASURE_MIN_ANCHOR {
            continue;
        }
        let pad_l = MEASURE_PAD.min(lf.len().saturating_sub(MEASURE_MIN_ANCHOR));
        let pad_r = MEASURE_PAD.min(rf.len().saturating_sub(MEASURE_MIN_ANCHOR));
        let alen_l = MEASURE_ANCHOR_LEN.min(lf.len() - pad_l);
        let alen_r = MEASURE_ANCHOR_LEN.min(rf.len() - pad_r);
        let la = if pad_l > 0 {
            &lf[lf.len() - pad_l - alen_l..lf.len() - pad_l]
        } else {
            &lf[lf.len() - alen_l..]
        };
        let ra = if pad_r > 0 {
            &rf[pad_r..pad_r + alen_r]
        } else {
            &rf[..alen_r]
        };
        let unit = if row.unit == 0 { 3 } else { row.unit };
        let span = row.span;
        let idx = active.len();
        let spec = RegionSpec {
            idx,
            start: 0,
            end: span,
            span,
            motifs: row.motif.clone(),
            unit,
            left_anchor: la.to_string(),
            right_anchor: ra.to_string(),
            left_mode: AnchorMode::Anchor,
            right_mode: AnchorMode::Anchor,
            pad_l,
            pad_r,
            l_start_t: 0,
            r_start_t: 0,
        };
        active.push(Active {
            k_left: k_for_anchor(la.chars().count()),
            k_right: k_for_anchor(ra.chars().count()),
            spec,
            counts_adj: BTreeMap::new(),
            counts_ext: BTreeMap::new(),
            counts_raw: BTreeMap::new(),
            counts: BTreeMap::new(),
            n_missing: 0,
        });
    }
    let median_len = {
        let mut ls: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
        ls.sort_unstable();
        ls[ls.len() / 2]
    };
    out.template_len = median_len;
    if active.is_empty() {
        return out;
    }
    let multi = active.len() > 1;
    let mut vec_counts: BTreeMap<Vec<i32>, u64> = BTreeMap::new();
    for sq in seqs {
        let mut vals: Vec<i32> = Vec::with_capacity(active.len());
        let mut ok_all = true;
        for rg in &mut active {
            let lparam = EdlibAlignParam::new(rg.k_left, AlignMode::Infix, AlignTask::Locations);
            let rparam = EdlibAlignParam::new(rg.k_right, AlignMode::Infix, AlignTask::Locations);
            let lres = match edlib_align(rg.spec.left_anchor.as_bytes(), sq.as_bytes(), &lparam) {
                Ok(r) if r.edit_distance >= 0 && !r.locations.is_empty() => r,
                _ => {
                    rg.n_missing += 1;
                    vals.push(0);
                    ok_all = false;
                    continue;
                }
            };
            let rres = match edlib_align(rg.spec.right_anchor.as_bytes(), sq.as_bytes(), &rparam) {
                Ok(r) if r.edit_distance >= 0 && !r.locations.is_empty() => r,
                _ => {
                    rg.n_missing += 1;
                    vals.push(0);
                    ok_all = false;
                    continue;
                }
            };
            let locs_l: Vec<(usize, usize)> = lres
                .locations
                .iter()
                .filter(|&&(_, e)| e != usize::MAX)
                .map(|&(s, e)| (s, e + 1))
                .collect();
            let locs_r: Vec<(usize, usize)> = rres
                .locations
                .iter()
                .filter(|&&(_, e)| e != usize::MAX)
                .map(|&(s, e)| (s, e + 1))
                .collect();
            if locs_l.is_empty() || locs_r.is_empty() {
                rg.n_missing += 1;
                vals.push(0);
                ok_all = false;
                continue;
            }
            let pad_sum = (rg.spec.pad_l + rg.spec.pad_r) as i64;
            let mut best: Option<(i64, usize, usize)> = None;
            for &(ls, le) in &locs_l {
                for &(rs, _re) in &locs_r {
                    let d = rs as i64 - le as i64 - pad_sum;
                    if !(0..=MEASURE_MAX_REGION_LEN).contains(&d) {
                        continue;
                    }
                    let cand = (d, ls, rs);
                    if best.as_ref().is_none_or(|b| cand < *b) {
                        best = Some(cand);
                    }
                }
            }
            if best.is_none() {
                let mut fb: Option<(i64, usize, usize, i64)> = None;
                for &(ls, le) in &locs_l {
                    for &(rs, _re) in &locs_r {
                        let d = rs as i64 - le as i64 - pad_sum;
                        if !(-20..=MEASURE_MAX_REGION_LEN).contains(&d) {
                            continue;
                        }
                        let cand = (d.abs(), ls, rs, d);
                        if fb.as_ref().is_none_or(|b| cand < *b) {
                            fb = Some(cand);
                        }
                    }
                }
                if let Some((_abs, ls, rs, d)) = fb {
                    best = Some((d, ls, rs));
                }
            }
            let Some((d, _ls, _rs)) = best else {
                rg.n_missing += 1;
                vals.push(0);
                ok_all = false;
                continue;
            };
            let d_i = d as i32;
            let ext = d.max(0) as i32;
            let adj = d.max(0) as i32;
            *rg.counts_raw.entry(d_i).or_insert(0) += 1;
            *rg.counts_ext.entry(ext).or_insert(0) += 1;
            *rg.counts_adj.entry(adj).or_insert(0) += 1;
            *rg.counts.entry(adj).or_insert(0) += 1;
            vals.push(adj);
        }
        if multi && ok_all {
            *vec_counts.entry(vals).or_insert(0) += 1;
        }
    }
    let mut regions = Vec::with_capacity(active.len());
    for rg in active {
        regions.push(RegionMeasurement {
            spec: rg.spec,
            k_left: rg.k_left,
            k_right: rg.k_right,
            counts_adj: rg.counts_adj,
            counts_ext: rg.counts_ext,
            counts_raw: rg.counts_raw,
            counts: rg.counts,
            n_missing: rg.n_missing,
        });
    }
    out.regions = regions;
    out.vec_counts = vec_counts;
    out
}

/// Run the `prod_v4t_d7` flank discovery independently for one amplicon.
pub fn discover_prod_v4t_d7(
    seqs: &[String],
    barcode: &str,
    primer: &str,
) -> Result<(LocusMeasurement, Vec<FlankRow>)> {
    if seqs.is_empty() {
        return Ok((measure_from_flanks(seqs, barcode, primer, &[]), Vec::new()));
    }
    let n_reads = seqs.len();
    let v4_template_len = pick_v4_template_len(seqs);
    let (mode_len, mut clusters) = cluster_reads_exact(seqs);
    let _ = mode_len;
    if clusters.is_empty() {
        return Ok((measure_from_flanks(seqs, barcode, primer, &[]), Vec::new()));
    }
    let ref_idx = choose_ref_cluster(&clusters, v4_template_len);
    for (i, c) in clusters.iter_mut().enumerate() {
        c.is_ref = i == ref_idx;
        c.is_coord_ref = i == ref_idx;
    }
    let ref_seq = clusters[ref_idx].consensus.clone();
    let coord_seq = ref_seq.clone();

    let mut regs_by_cidx: Vec<Vec<Reg>> = Vec::with_capacity(clusters.len());
    for c in &clusters {
        let hits = ssr::find_ssr_hits_v09(&c.consensus)
            .with_context(|| format!("hp_tr_finder(v09) failed for {barcode}/{primer} cluster"))?;
        regs_by_cidx.push(parse_regions_from_hits(&hits, MIN_SSR_LEN, HIT_MERGE_GAP));
    }

    let mut instances: Vec<Instance> = Vec::new();
    for (ci, c) in clusters.iter().enumerate() {
        let hits = &regs_by_cidx[ci];
        if hits.is_empty() {
            continue;
        }
        let qseq = &c.consensus;
        let mapped: Option<(Vec<usize>, Vec<usize>)> = if qseq == &coord_seq {
            None
        } else {
            let cigar = global_path_cigar(qseq, &coord_seq)?;
            Some(boundary_maps(&cigar, qseq.len(), coord_seq.len()))
        };
        let reliable = c.is_coord_ref
            || (c.n_group >= RELIABLE_MIN_READS
                && c.n_group as f64 / n_reads.max(1) as f64 >= RELIABLE_MIN_FRAC);
        let cluster_frac = c.n_group as f64 / n_reads.max(1) as f64;
        for rg in hits {
            let (mut ms, mut me) = match &mapped {
                None => (rg.start, rg.end),
                Some((q2t, _t2q)) => {
                    let qlen = qseq.len();
                    let s_idx = rg.start.min(qlen).max(0);
                    let e_idx = rg.end.min(qlen).max(0);
                    let mut s = q2t[s_idx];
                    let mut e = q2t[e_idx];
                    if e < s {
                        std::mem::swap(&mut s, &mut e);
                    }
                    (s, e)
                }
            };
            ms = ms.min(coord_seq.len());
            me = me.max(ms).min(coord_seq.len());
            instances.push(Instance {
                cidx: ci,
                qseq: qseq.clone(),
                start: rg.start,
                end: rg.end,
                span: rg.span,
                unit: rg.unit,
                motifs: rg.motifs.clone(),
                motif_norms: rg.motif_norms.clone(),
                ms,
                me,
                n_group: c.n_group,
                is_mode: c.is_mode,
                is_ref: c.is_ref,
                reliable,
                cluster_frac,
            });
        }
    }
    if instances.is_empty() {
        return Ok((measure_from_flanks(seqs, barcode, primer, &[]), Vec::new()));
    }

    // star locus merging
    let mut corder: Vec<usize> = (0..clusters.len()).collect();
    corder.sort_by(|&a, &b| {
        let a_coord = if clusters[a].is_coord_ref { 0 } else { 1 };
        let b_coord = if clusters[b].is_coord_ref { 0 } else { 1 };
        let a_rel = if instances.iter().any(|x| x.reliable && x.cidx == a) {
            0
        } else {
            1
        };
        let b_rel = if instances.iter().any(|x| x.reliable && x.cidx == b) {
            0
        } else {
            1
        };
        a_coord
            .cmp(&b_coord)
            .then_with(|| a_rel.cmp(&b_rel))
            .then_with(|| clusters[b].n_group.cmp(&clusters[a].n_group))
            .then_with(|| clusters[a].length.cmp(&clusters[b].length))
    });
    let mut ordered: Vec<Instance> = Vec::new();
    for ci in corder {
        let mut lst: Vec<&Instance> = instances.iter().filter(|x| x.cidx == ci).collect();
        lst.sort_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));
        ordered.extend(lst.into_iter().cloned());
    }
    let mut loci: Vec<Locus> = Vec::new();
    for inst in ordered {
        let mut best: Option<(usize, i64)> = None; // (index, gap)
        for (li, loc) in loci.iter().enumerate() {
            let gap_a = inst.ms as i64 - loc.seed_me as i64;
            let gap_b = loc.seed_ms as i64 - inst.me as i64;
            let gap = gap_a.max(gap_b);
            if gap <= LOCUS_MERGE_GAP as i64 && best.is_none_or(|(_, bg)| gap < bg) {
                best = Some((li, gap));
            }
        }
        if let Some((li, _)) = best {
            let loc = &mut loci[li];
            loc.instances.push(inst.clone());
            loc.lo = loc.lo.min(inst.ms);
            loc.hi = loc.hi.max(inst.me);
        } else {
            let ms = inst.ms;
            let me = inst.me;
            loci.push(Locus {
                seed_ms: ms,
                seed_me: me,
                lo: ms,
                hi: me,
                instances: vec![inst],
            });
        }
    }
    loci.sort_by(|a, b| {
        (a.lo, a.hi, a.seed_ms, a.seed_me).cmp(&(b.lo, b.hi, b.seed_ms, b.seed_me))
    });

    let mut accepted: Vec<Accepted> = Vec::new();
    for (li, loc) in loci.iter().enumerate() {
        let insts = &loc.instances;
        let mode_detected = insts.iter().any(|x| x.is_mode);
        let ref_detected = insts.iter().any(|x| x.is_ref);
        let rel_insts: Vec<&Instance> = insts.iter().filter(|x| x.reliable).collect();
        let ref_insts: Vec<&Instance> = insts.iter().filter(|x| x.is_ref).collect();
        let (_ms, _me, left_flank, right_flank, flank_source, rep): (
            usize,
            usize,
            String,
            String,
            String,
            &Instance,
        ) = if !ref_insts.is_empty() {
            let rep = max_first_by(&ref_insts, |x| (x.span, -(x.start as i64))).unwrap();
            let ms = rep.start;
            let me = rep.end;
            let lf = ref_seq
                .get(ms.saturating_sub(FLANK_LEN)..ms.min(ref_seq.len()))
                .unwrap_or("")
                .to_string();
            let rf = ref_seq
                .get(me.min(ref_seq.len())..(me + FLANK_LEN).min(ref_seq.len()))
                .unwrap_or("")
                .to_string();
            (ms, me, lf, rf, "ref".to_string(), rep)
        } else {
            let pool: Vec<&Instance> = if !rel_insts.is_empty() {
                rel_insts.clone()
            } else {
                insts.iter().collect()
            };
            let rep = max_first_by(&pool, |x| (x.n_group, x.span)).unwrap();
            let ms = rep.start;
            let me = rep.end;
            let qseq = &rep.qseq;
            let lf = qseq
                .get(ms.saturating_sub(FLANK_LEN)..ms.min(qseq.len()))
                .unwrap_or("")
                .to_string();
            let rf = qseq
                .get(me.min(qseq.len())..(me + FLANK_LEN).min(qseq.len()))
                .unwrap_or("")
                .to_string();
            let source = if !rel_insts.is_empty() {
                "allele"
            } else {
                "allele_weak"
            };
            (ms, me, lf, rf, source.to_string(), rep)
        };
        let flank_ok = left_flank.len() >= MIN_FLANK_LEN && right_flank.len() >= MIN_FLANK_LEN;
        let mut homology_ok = true;
        let mut hom_l = 1.0f64;
        let mut hom_r = 1.0f64;
        if flank_source.starts_with("allele")
            && left_flank.len() >= 15
            && right_flank.len() >= 15
            && !coord_seq.is_empty()
        {
            let l15 = &left_flank[left_flank.len() - 15..];
            let r15 = &right_flank[..15];
            let (lp, lid) = best_global_match(&coord_seq, l15, 0);
            let min_pos = lp.map(|p| p + l15.len()).unwrap_or(0);
            let (rp, rid) = best_global_match(&coord_seq, r15, min_pos);
            hom_l = lid;
            hom_r = rid;
            homology_ok = lp.is_some() && rp.is_some() && lid >= 0.75 && rid >= 0.75;
        }
        let la12 = &left_flank[left_flank.len().saturating_sub(VALIDATION_ANCHOR_LEN)..];
        let ra_end = right_flank.len().min(VALIDATION_ANCHOR_LEN);
        let ra12 = &right_flank[..ra_end];
        let (n_sup, inters) = scan_reads(seqs, la12, ra12);
        let anchor_frac = if n_reads > 0 {
            n_sup as f64 / n_reads as f64
        } else {
            0.0
        };
        let (rep_sup, best_pur, _best_inter) =
            repeat_support_of(&inters, MIN_SSR_LEN, REPEAT_PURITY_MIN, REPEAT_TOP_INTERS);
        let rep_frac = if n_reads > 0 {
            rep_sup as f64 / n_reads as f64
        } else {
            0.0
        };
        let n_reliable = insts.iter().filter(|x| x.reliable).count();
        let max_span = insts.iter().map(|x| x.span).max().unwrap_or(0);
        let cluster_reads = insts.iter().map(|x| x.n_group).max().unwrap_or(0);
        let cluster_frac = insts.iter().map(|x| x.cluster_frac).fold(0.0f64, f64::max);
        let mut norms: BTreeSet<String> = BTreeSet::new();
        for x in insts {
            for n in &x.motif_norms {
                norms.insert(n.clone());
            }
        }
        let motif_norms = norms.into_iter().collect::<Vec<_>>().join(";");
        let is_hard = if ref_detected { 0 } else { 1 };
        if !flank_ok {
            continue;
        }
        if !passes_validation(n_reads, ref_detected, n_sup, anchor_frac, rep_sup, rep_frac) {
            continue;
        }
        let region_id = format!("{}_l{}", primer, li);
        let span = rep.span;
        let mut row = FlankRow::blank(barcode, primer);
        row.region_id = region_id.clone();
        row.left_flank = left_flank.clone();
        row.right_flank = right_flank.clone();
        row.support = n_sup.to_string();
        row.support_frac = format!("{:.4}", anchor_frac);
        row.unit = rep.unit.to_string();
        row.motif = rep.motifs.clone();
        row.n_reads = n_reads.to_string();
        row.anchor_support_reads = n_sup.to_string();
        row.anchor_frac = format!("{:.4}", anchor_frac);
        row.repeat_support_reads = rep_sup.to_string();
        row.repeat_frac = format!("{:.4}", rep_frac);
        row.max_inter_purity = format!("{:.3}", best_pur);
        row.cluster_support = rep.n_group.to_string();
        row.cluster_reads = cluster_reads.to_string();
        row.cluster_frac = format!("{:.4}", cluster_frac);
        row.n_instances = insts.len().to_string();
        row.n_reliable_instances = n_reliable.to_string();
        row.mode_detected = if mode_detected { "1" } else { "0" }.to_string();
        row.ref_detected = if ref_detected { "1" } else { "0" }.to_string();
        row.is_hard_candidate = is_hard.to_string();
        row.flank_source = flank_source.clone();
        row.flank_len_l = left_flank.len().to_string();
        row.flank_len_r = right_flank.len().to_string();
        row.homology_ok = if homology_ok { "1" } else { "0" }.to_string();
        row.homology_l = format!("{:.2}", hom_l);
        row.homology_r = format!("{:.2}", hom_r);
        row.locus_ms = loc.seed_ms.to_string();
        row.locus_me = loc.seed_me.to_string();
        row.locus_lo = loc.lo.to_string();
        row.locus_hi = loc.hi.to_string();
        row.max_span = max_span.to_string();
        row.rep_span = rep.span.to_string();
        row.span = rep.span.to_string();
        row.motif_norms = motif_norms;
        accepted.push(Accepted {
            region_id,
            left_flank,
            right_flank,
            span,
            unit: rep.unit,
            motif: rep.motifs.clone(),
            row,
        });
    }
    let eval = measure_from_flanks(seqs, barcode, primer, &accepted);
    let flank_rows: Vec<FlankRow> = accepted.into_iter().map(|a| a.row).collect();
    Ok((eval, flank_rows))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    fn j_u64(v: &Value) -> u64 {
        v.as_u64().expect("unsigned integer")
    }
    fn j_i64(v: &Value) -> i64 {
        v.as_i64().expect("signed integer")
    }
    fn j_str(v: &Value) -> &str {
        v.as_str().expect("string")
    }
    fn pairs_i32(v: &Value) -> BTreeMap<i32, u64> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|p| {
                let a = p.as_array().unwrap();
                (j_i64(&a[0]) as i32, j_u64(&a[1]))
            })
            .collect()
    }
    fn pairs_usize(v: &Value) -> BTreeMap<usize, u64> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|p| {
                let a = p.as_array().unwrap();
                (j_u64(&a[0]) as usize, j_u64(&a[1]))
            })
            .collect()
    }

    #[test]
    fn prod_v4t_d7_matches_golden_fixtures() {
        let text = include_str!("../tests/fixtures/flank_cases.json");
        let cases: Vec<Value> = serde_json::from_str(text).unwrap();
        assert!(!cases.is_empty());
        for case in cases {
            let name = j_str(&case["name"]);
            let barcode = j_str(&case["barcode"]);
            let primer = j_str(&case["primer"]);
            let reads: Vec<String> = case["reads"]
                .as_array()
                .unwrap()
                .iter()
                .map(|s| j_str(s).to_string())
                .collect();
            let (got_meas, got_rows) = discover_prod_v4t_d7(&reads, barcode, primer).unwrap();

            let exp_rows = case["flanks"].as_array().unwrap();
            assert_eq!(got_rows.len(), exp_rows.len(), "case {name}: flank rows");
            let mut sorted_got = got_rows.clone();
            sorted_got.sort_by(|a, b| a.region_id.cmp(&b.region_id));
            for (i, (g, e)) in sorted_got.iter().zip(exp_rows.iter()).enumerate() {
                let gf = g.fields();
                for (ci, col) in FLANK_COLUMNS.iter().enumerate() {
                    let ev = if e.is_object() {
                        j_str(&e[*col])
                    } else {
                        panic!("row must be object");
                    };
                    assert_eq!(gf[ci], ev, "case {name} row {i} col {col}");
                }
            }

            let exp = &case["measurement"];
            assert_eq!(got_meas.n_reads, j_u64(&exp["n_reads"]), "{name}: n_reads");
            assert_eq!(
                got_meas.template_len,
                j_u64(&exp["template_len"]) as usize,
                "{name}: template_len"
            );
            assert_eq!(
                got_meas.raw_len_counts,
                pairs_usize(&exp["raw_len_counts"]),
                "{name}: raw_len_counts"
            );
            let exp_regs = exp["regions"].as_array().unwrap();
            assert_eq!(got_meas.regions.len(), exp_regs.len(), "{name}: regions");
            for (i, (g, e)) in got_meas.regions.iter().zip(exp_regs.iter()).enumerate() {
                let es = &e["spec"];
                assert_eq!(g.spec.idx, j_u64(&es["idx"]) as usize, "{name}[{i}]: idx");
                assert_eq!(
                    g.spec.start,
                    j_u64(&es["start"]) as usize,
                    "{name}[{i}]: start"
                );
                assert_eq!(g.spec.end, j_u64(&es["end"]) as usize, "{name}[{i}]: end");
                assert_eq!(
                    g.spec.span,
                    j_u64(&es["span"]) as usize,
                    "{name}[{i}]: span"
                );
                assert_eq!(g.spec.motifs, j_str(&es["motifs"]), "{name}[{i}]: motifs");
                assert_eq!(
                    g.spec.unit,
                    j_u64(&es["unit"]) as usize,
                    "{name}[{i}]: unit"
                );
                assert_eq!(
                    g.spec.left_anchor,
                    j_str(&es["left_anchor"]),
                    "{name}[{i}]: left_anchor"
                );
                assert_eq!(
                    g.spec.right_anchor,
                    j_str(&es["right_anchor"]),
                    "{name}[{i}]: right_anchor"
                );
                assert_eq!(
                    g.spec.pad_l,
                    j_u64(&es["pad_l"]) as usize,
                    "{name}[{i}]: pad_l"
                );
                assert_eq!(
                    g.spec.pad_r,
                    j_u64(&es["pad_r"]) as usize,
                    "{name}[{i}]: pad_r"
                );
                assert_eq!(g.k_left, j_i64(&e["k_left"]) as i32, "{name}[{i}]: k_left");
                assert_eq!(
                    g.k_right,
                    j_i64(&e["k_right"]) as i32,
                    "{name}[{i}]: k_right"
                );
                assert_eq!(
                    g.counts_adj,
                    pairs_i32(&e["counts_adj"]),
                    "{name}[{i}]: counts_adj"
                );
                assert_eq!(
                    g.counts_ext,
                    pairs_i32(&e["counts_ext"]),
                    "{name}[{i}]: counts_ext"
                );
                assert_eq!(
                    g.counts_raw,
                    pairs_i32(&e["counts_raw"]),
                    "{name}[{i}]: counts_raw"
                );
                assert_eq!(g.counts, pairs_i32(&e["counts"]), "{name}[{i}]: counts");
                assert_eq!(
                    g.n_missing,
                    j_u64(&e["n_missing"]),
                    "{name}[{i}]: n_missing"
                );
            }
            let mut exp_vec: BTreeMap<Vec<i32>, u64> = BTreeMap::new();
            for e in exp["vec_counts"].as_array().unwrap() {
                let v: Vec<i32> = e["vec"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| j_i64(x) as i32)
                    .collect();
                exp_vec.insert(v, j_u64(&e["count"]));
            }
            assert_eq!(got_meas.vec_counts, exp_vec, "{name}: vec_counts");
        }
    }

    #[test]
    fn helper_primitives_match_python_semantics() {
        assert_eq!(norm_motif("TC"), "CT");
        assert_eq!(norm_motif("GAGA"), "AGAG");
        assert_eq!(
            consensus_of(&["ACGT".to_string(), "ACGA".to_string()]),
            "ACGA"
        );
        let (pur, motif, k) = tandem_repeat_purity("ACACACACACAC");
        assert_eq!(k, 2);
        assert_eq!(motif.as_deref(), Some("AC"));
        assert_eq!(pur, 1.0);
        let (q, t) = boundary_maps("2=1I1=1D1=", 4, 4);
        assert_eq!(q.len(), 5);
        assert_eq!(t.len(), 5);
    }

    #[test]
    fn v09_finder_drops_overlapping_same_motif_chain() {
        // Regression for hp_tr_finder 0.9 non-overlap chain semantics.
        let seq = "GGAGAGGAGAGGAGAGAGAGGAGAGGAGAGG";
        let hits = crate::ssr::find_ssr_hits_v09(seq).unwrap();
        let motifs: Vec<(&str, usize, usize)> = hits
            .iter()
            .map(|h| (h.motif.as_str(), h.start, h.end))
            .collect();
        assert!(motifs.contains(&("AGAGG", 16, 31)));
        assert!(!motifs.contains(&("GAGAG", 15, 30)));
    }
}

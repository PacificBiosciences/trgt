//! Stage-2 read-level SSR repeat boundary normalization.
//!
//! Stage 1 (template selection, SSR hit discovery, region specs, flank
//! anchors and the initial anchor-to-anchor measurement interval `[l, r)`)
//! is unchanged.  For each read and each region, this module inspects the
//! read substring around `[l, r)` and normalizes the measured length to the
//! canonical repeat tract for the region's motif/unit.
//!
//! Algorithm (deterministic, conservative):
//! 1. The region is only normalized when all motif tokens in `spec.motifs`
//!    reduce to one primitive cyclic rotation class (e.g. `AG` or
//!    `TC;CT`), `spec.unit` equals the primitive motif length, and the
//!    template's annotated region sequence itself is a high-purity tandem
//!    repeat (best-rotation base match fraction >= `min_template_purity`,
//!    default 0.98; checked by the caller).  Otherwise `None` is returned
//!    and the original anchor-based length is kept.
//! 2. A bounded read window `[l - ext, r + ext)` (default `ext = 24`) is
//!    scanned for maximal exact runs matching any cyclic rotation of the
//!    primitive motif, aligned to absolute read coordinates
//!    (`read[i] == rotation[i % unit]`).  Runs shorter than
//!    `min_side_units * unit` (default 2 units) are discarded, which removes
//!    short chance matches in flanking sequence.
//! 3. Runs are merged into a tract when the gap between two non-overlapping
//!    runs is at most `max_gap_bp` (default 3 bp), both the current tract and
//!    the added run have length at least `min_side_units * unit`, and the
//!    resulting span has purity `covered_bases / span >= min_purity`
//!    (default 0.75).  Merging may join runs from different cyclic rotations,
//!    which allows single-base indel/sequencing errors inside long repeats
//!    (a phase shift between rotations) while still stopping at real
//!    interruptions/flanks.  Overlapping runs are never merged, avoiding
//!    accidental extension into adjacent motif-like flank sequence.
//! 4. Each merged tract is trimmed to complete motif units by flooring its
//!    span to a multiple of `unit`.  This trims partial/non-motif flank
//!    bases absorbed at measurement edges (e.g. the `ACAG` spacer in S09
//!    PM08F 1213 short reads) and keeps real repeat units clipped by an
//!    anchor (e.g. the last `AGAG` of the 1208 long reads), because the run
//!    scan extends into the flank before trimming.
//! 5. The tract overlapping the measured interval `[l, r)` most (in bases;
//!    ties: longer span, larger normalized length, leftmost) is selected.
//!    The normalization is rejected (returning `None`, i.e. fallback to the
//!    original anchor-based length) unless the selected tract overlaps at
//!    least `min_overlap_frac` (default 0.5) of the measured interval,
//!    has normalized length >= `min_component_bp` (default 2), changes the
//!    length by at least `min_adjust_units * unit` (default one full motif
//!    unit; sub-unit changes are presumed stutter/anchor jitter and left
//!    untouched), and changes it by at most `max_adjust` bp (default 30).
//!
//! Limitations:
//! - Regions with multiple distinct motif classes (tokens separated by `;`
//!   or `,`, e.g. `CAAx3;AAGAx6` or `ACCx3,CAx5`) are left unchanged by
//!   design; malformed motif tokens also disable normalization.
//! - Homopolymer-rich or very low-complexity flanks can still create
//!   near-repeat runs; the bounded window and purity/extension checks keep
//!   this conservative, but a genuine adjacent repeat within the window can
//!   occasionally be merged.
//! - Low-depth/degenerate reads with no confident tract automatically fall
//!   back to the stage-1 measurement.

use crate::model::SsrHit;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormalizeConfig {
    /// Bounded expansion into the flank on each side of the measured interval.
    pub ext: usize,
    /// Minimum tract/run length in motif units for merging and candidate runs.
    pub min_side_units: usize,
    /// Maximum gap (bp) bridged between two runs.
    pub max_gap_bp: usize,
    /// Minimum covered-base purity for a merged tract.
    pub min_purity: f64,
    /// Minimum fraction of the measured interval overlapped by the chosen tract.
    pub min_overlap_frac: f64,
    /// Minimum required |normalized - original| length change in motif units.
    pub min_adjust_units: usize,
    /// Maximum allowed |normalized - original| length change (bp).
    pub max_adjust: i32,
    /// Minimum normalized tract length (bp).
    pub min_component_bp: usize,
    /// Minimum purity of the template's own annotated region sequence.
    pub min_template_purity: f64,
}

impl Default for NormalizeConfig {
    fn default() -> Self {
        Self {
            ext: 24,
            min_side_units: 2,
            max_gap_bp: 1,
            min_purity: 0.75,
            min_overlap_frac: 0.5,
            min_adjust_units: 1,
            max_adjust: 30,
            min_component_bp: 2,
            min_template_purity: 0.98,
        }
    }
}

fn primitive_root(m: &[u8]) -> &[u8] {
    let n = m.len();
    for d in 1..=n {
        if n.is_multiple_of(d) && (0..n).all(|i| m[i] == m[i % d]) {
            return &m[..d];
        }
    }
    m
}

fn rotations(m: &[u8]) -> Vec<Vec<u8>> {
    let n = m.len();
    let mut out: Vec<Vec<u8>> = Vec::with_capacity(n);
    for i in 0..n {
        let mut r = Vec::with_capacity(n);
        r.extend_from_slice(&m[i..]);
        r.extend_from_slice(&m[..i]);
        if !out.contains(&r) {
            out.push(r);
        }
    }
    out
}

/// Parse `spec.motifs` (e.g. `AGx7` or `TCx4;CTx52`) into one primitive
/// motif sequence if all tokens share one primitive cyclic rotation class.
fn single_motif_class(motifs: &str, unit: usize) -> Option<Vec<u8>> {
    if unit == 0 {
        return None;
    }
    let mut roots: Vec<Vec<u8>> = Vec::new();
    for tok in motifs.split([';', ',']) {
        let tok = tok.trim();
        if tok.is_empty() {
            return None;
        }
        let m = if let Some((m, reps)) = tok.split_once('x') {
            if m.is_empty()
                || reps.is_empty()
                || !reps.bytes().all(|b| b.is_ascii_digit())
                || reps.parse::<usize>().ok()? == 0
            {
                return None;
            }
            m
        } else {
            tok
        };
        if m.is_empty() || !m.bytes().all(|b| b.is_ascii_alphabetic()) {
            return None;
        }
        let root = primitive_root(m.as_bytes()).to_vec();
        if !roots.iter().any(|r| r == &root) {
            roots.push(root);
        }
    }
    if roots.is_empty() {
        return None;
    }
    let first = &roots[0];
    let u = first.len();
    if u == 0 || unit != u {
        return None;
    }
    // Every root must have the same length and cyclic rotation class.
    let class0 = rotations(first)
        .into_iter()
        .min()
        .expect("non-empty primitive root");
    for r in &roots[1..] {
        if r.len() != u {
            return None;
        }
        if rotations(r).into_iter().min() != Some(class0.clone()) {
            return None;
        }
    }
    Some(first.clone())
}

#[derive(Clone, Copy, Debug)]
struct Run {
    start: usize,
    end: usize,
}

#[derive(Clone, Copy, Debug)]
struct Candidate {
    a: usize,
    span: usize,
    norm: usize,
    ov: usize,
    ov_frac: f64,
}

/// Fraction of bases in the template's annotated region slice that match the
/// best cyclic rotation of its single motif class.  Returns 0.0 when the
/// region is not a single motif class (and thus not eligible for stage-2).
pub fn template_region_purity(
    template: &[u8],
    start: usize,
    end: usize,
    motifs: &str,
    unit: usize,
) -> f64 {
    if start >= end || end > template.len() {
        return 0.0;
    }
    let Some(m) = single_motif_class(motifs, unit) else {
        return 0.0;
    };
    let u = m.len();
    let slice = &template[start..end];
    let mut best = 0usize;
    for pat in rotations(&m) {
        let matches = (0..slice.len())
            .filter(|&i| slice[i] == pat[(start + i) % u])
            .count();
        if matches > best {
            best = matches;
        }
    }
    best as f64 / slice.len() as f64
}

/// Normalize the measured SSR region length for one read.
///
/// Returns `Some(normalized_length)` when a confident canonical repeat tract
/// is found around `[l, r)`, or `None` to signal fallback to the original
/// anchor-based length.  `read` is ASCII sequence bytes.
pub fn normalize_read_len(
    read: &[u8],
    l: i64,
    r: i64,
    motifs: &str,
    unit: usize,
    cfg: &NormalizeConfig,
) -> Option<i32> {
    if l < 0 || r < 0 || l > r || (r as usize) > read.len() {
        return None;
    }
    let l = l as usize;
    let r = r as usize;
    let orig = r - l;
    let m = single_motif_class(motifs, unit)?;
    let u = m.len();
    let pats = rotations(&m);
    let wl = l.saturating_sub(cfg.ext);
    let wr = r.saturating_add(cfg.ext).min(read.len());
    if wr.saturating_sub(wl) < u {
        return None;
    }
    let min_side = cfg.min_side_units.saturating_mul(u).max(u);

    // Maximal exact-match runs for every cyclic rotation, aligned to the
    // absolute read coordinate modulo `u`.
    let mut runs: Vec<Run> = Vec::new();
    for pat in &pats {
        let n = wr - wl;
        let mut i = 0usize;
        while i < n {
            let abs = wl + i;
            if read[abs] == pat[abs % u] {
                let mut j = i;
                while j < n {
                    let a = wl + j;
                    if read[a] != pat[a % u] {
                        break;
                    }
                    j += 1;
                }
                if j - i >= min_side {
                    let start = wl + i;
                    let end = wl + j;
                    // A run touching the scan-window edge may continue
                    // outside the window; reject it rather than emitting a
                    // clipped length as a complete tract.
                    if start > wl && end < wr {
                        runs.push(Run { start, end });
                    }
                }
                i = j;
            } else {
                i += 1;
            }
        }
    }
    runs.sort_by_key(|r| (r.start, r.end));
    runs.dedup_by_key(|r| (r.start, r.end));
    if runs.is_empty() {
        return None;
    }

    let mut candidates: Vec<Candidate> = Vec::new();
    let mut seen: Vec<(usize, usize)> = Vec::new();
    for seed in 0..runs.len() {
        let mut comp: Vec<usize> = vec![seed];
        let mut in_comp = vec![false; runs.len()];
        in_comp[seed] = true;
        for _ in 0..runs.len().max(1) {
            let mut changed = false;
            // Direction 0 = right, 1 = left (matches reference order).
            for dir in 0..2 {
                let cur_cov: usize = comp.iter().map(|&k| runs[k].end - runs[k].start).sum();
                let a = comp.iter().map(|&k| runs[k].start).min().unwrap();
                let b = comp.iter().map(|&k| runs[k].end).max().unwrap();
                let mut best: Option<((usize, i64, i64), usize)> = None;
                for (idx, run) in runs.iter().enumerate() {
                    if in_comp[idx] {
                        continue;
                    }
                    let (gap, tie2, new_len) = if dir == 0 {
                        if run.start < b {
                            continue;
                        }
                        (run.start - b, -(run.end as i64), run.end - run.start)
                    } else {
                        if run.end > a {
                            continue;
                        }
                        (a - run.end, run.start as i64, run.end - run.start)
                    };
                    if gap > cfg.max_gap_bp {
                        continue;
                    }
                    if (b - a) < min_side || new_len < min_side {
                        continue;
                    }
                    let span = run.end.max(b) - run.start.min(a);
                    let purity = (cur_cov + new_len) as f64 / span as f64;
                    if cfg.min_purity.is_nan() || purity.is_nan() || purity < cfg.min_purity {
                        continue;
                    }
                    let key = (gap, tie2, -(new_len as i64));
                    if best.is_none_or(|(bk, _)| key < bk) {
                        best = Some((key, idx));
                    }
                }
                if let Some((_, idx)) = best {
                    comp.push(idx);
                    in_comp[idx] = true;
                    comp.sort_by_key(|&k| runs[k].start);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let a = comp.iter().map(|&k| runs[k].start).min().unwrap();
        let b = comp.iter().map(|&k| runs[k].end).max().unwrap();
        if seen.contains(&(a, b)) {
            continue;
        }
        seen.push((a, b));
        let span = b - a;
        let norm = (span / u) * u;
        if norm < cfg.min_component_bp {
            continue;
        }
        let ov = r.min(b).saturating_sub(l.max(a)).min(norm);
        if ov == 0 {
            continue;
        }
        candidates.push(Candidate {
            a,
            span,
            norm,
            ov,
            ov_frac: ov as f64 / orig.max(1) as f64,
        });
    }
    if candidates.is_empty() {
        return None;
    }
    let mut best: Option<Candidate> = None;
    let mut best_key: (usize, usize, usize, i64) = (0, 0, 0, i64::MIN);
    for c in candidates {
        let key = (c.ov, c.span, c.norm, -(c.a as i64));
        if best.is_none() || key > best_key {
            best_key = key;
            best = Some(c);
        }
    }
    let best = best?;
    if cfg.min_overlap_frac.is_nan() || best.ov_frac.is_nan() || best.ov_frac < cfg.min_overlap_frac
    {
        return None;
    }
    let diff = best.norm.abs_diff(orig);
    let min_adjust = (cfg.min_adjust_units as u128).saturating_mul(u as u128);
    if (diff as u128) < min_adjust {
        return None;
    }
    if cfg.max_adjust < 0 || diff > cfg.max_adjust as usize {
        return None;
    }
    i32::try_from(best.norm).ok()
}

// Keep SsrHit import referenced if this module is used standalone in tests.
#[allow(dead_code)]
fn _hit_marker(_: &SsrHit) {}

#[cfg(test)]
mod tests {
    use super::*;

    fn norm_cfg(
        read: &str,
        l: i64,
        r: i64,
        motifs: &str,
        unit: usize,
        cfg: &NormalizeConfig,
    ) -> Option<i32> {
        normalize_read_len(read.as_bytes(), l, r, motifs, unit, cfg)
    }

    fn norm(read: &str, l: i64, r: i64, motifs: &str, unit: usize) -> Option<i32> {
        norm_cfg(read, l, r, motifs, unit, &NormalizeConfig::default())
    }

    #[test]
    fn s09_short_read_trims_acag_spacer() {
        let read = "TGCATATGTTAGAGAGAGAGAGAGACAGGGTTTGGGAGGCAAGG";
        // measured interval [10, 28) = AG*7 + ACAG (18 bp) in 1213 template
        assert_eq!(norm(read, 10, 28, "AGx20", 2), Some(14));
    }

    #[test]
    fn s09_long_read_extends_clipped_repeat() {
        let read = "TGCATATGTTAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGGGTTTGGGAGGCAAGG";
        // measured interval [10, 46) = first 36 bp of the 40 bp AG*20 tract
        assert_eq!(norm(read, 10, 46, "AGx7", 2), Some(40));
    }

    #[test]
    fn canonical_repeat_without_boundary_error_falls_back() {
        let read = "TGCATATGTTAGAGAGAGAGAGAGACAGGGTTTGGGAGGCAAGG";
        // Clean AG*7 interval already canonical: fallback keeps original 14.
        assert_eq!(norm(read, 10, 24, "AGx7", 2), None);
        let cfg = NormalizeConfig {
            min_adjust_units: 0,
            ..NormalizeConfig::default()
        };
        assert_eq!(norm_cfg(read, 10, 24, "AGx7", 2, &cfg), Some(14));
    }

    #[test]
    fn trims_non_motif_left_flank_and_trims_extra_right_flank() {
        // AGC tract starts 3 bp after l and TAG follows the tract.
        let read = "TAGGGCTAGTGTAGGAGGAGCAGCAGCAGCAGCGGCTTGTATTTCCT";
        // interval [17, 35) includes AGG + AGC*5 = 18 bp
        assert_eq!(norm(read, 17, 35, "AGCx4", 3), Some(15));
    }

    #[test]
    fn bridges_single_base_interruption_between_long_runs() {
        let read = "CGCGGCGGAGGCGGCGGTAGCCCATCCTTT";
        // measured interval [5, 23) = CGGCGGAGGCGGCGGTAG (18 bp)
        assert_eq!(norm(read, 5, 23, "CGGx3", 3), Some(15));
    }

    #[test]
    fn handles_rotation_class_and_phase_shift() {
        let cfg = NormalizeConfig {
            min_adjust_units: 0,
            ..NormalizeConfig::default()
        };
        let read = "ACGTCCACAGAGAAGAAGAAGAAGGTTCAGCC";
        assert_eq!(norm_cfg(read, 10, 22, "AGAx4", 3, &cfg), Some(12));
    }

    #[test]
    fn falls_back_for_multi_class_motifs() {
        let read = "CAACAACAAGCTGGAAGCAAGAAAGAAAGAAAGAAAGAAAGA";
        assert_eq!(norm(read, 0, 42, "CAAx3;AAGAx6", 3), None);
    }

    #[test]
    fn falls_back_when_no_confident_tract() {
        let read = "TTTTTTGGGGGGCCCCCCAAAAAA";
        assert_eq!(norm(read, 5, 11, "AGx3", 2), None);
    }

    #[test]
    fn falls_back_when_interval_invalid() {
        assert_eq!(norm("AGAGAG", -1, 4, "AGx3", 2), None);
        assert_eq!(norm("AGAGAG", 4, 2, "AGx3", 2), None);
        assert_eq!(norm("AGAGAG", 0, 100, "AGx3", 2), None);
    }

    #[test]
    fn template_region_purity_accepts_pure_and_rejects_interrupted() {
        let tmpl = b"CCCGAGAGAGAGACCC";
        assert!((template_region_purity(tmpl, 3, 13, "AGx5", 2) - 1.0).abs() < 1e-9);
        // Single non-motif base inside the slice drops purity below 1.
        let interrupted = b"CCCGAGACAGAGACCC";
        let p = template_region_purity(interrupted, 3, 13, "AGx5", 2);
        assert!((0.0..1.0).contains(&p));
        assert_eq!(
            template_region_purity(interrupted, 3, 10, "TCx3;ACx2", 2),
            0.0
        );
    }

    #[test]
    fn phase_shift_insertion_bridges_and_changes_length() {
        let read = format!("TT{}T{}GG", "AG".repeat(10), "AG".repeat(10));
        // Interval [2, 43) spans both AG*10 runs and the single inserted T.
        assert_eq!(norm(&read, 2, 43, "AGx10", 2), None);
        let cfg = NormalizeConfig {
            min_adjust_units: 0,
            ..NormalizeConfig::default()
        };
        assert_eq!(norm_cfg(&read, 2, 43, "AGx10", 2, &cfg), Some(40));
    }

    #[test]
    fn default_gap_bridges_one_base_but_not_two_bases() {
        assert_eq!(NormalizeConfig::default().max_gap_bp, 1);
        let read = format!(
            "{}TT{}{}{}",
            "T".repeat(10),
            "AG".repeat(10),
            "TT",
            "AG".repeat(10)
        );
        let l = 10i64;
        let r = (read.len() - 10) as i64;
        let cfg = NormalizeConfig {
            min_overlap_frac: 0.0,
            min_adjust_units: 0,
            ..NormalizeConfig::default()
        };
        // A 2 bp gap is not bridged: only one 20 bp run is selected.
        assert_eq!(norm_cfg(&read, l, r, "AGx10", 2, &cfg), Some(20));
    }

    #[test]
    fn rejects_window_boundary_truncated_runs() {
        let read = format!("{}{}{}", "T".repeat(20), "AG".repeat(50), "T".repeat(20));
        // The true AG tract is 100 bp; a clipped 34/38 bp run must not be emitted.
        assert_eq!(norm(&read, 20, 30, "AGx7", 2), None);
        assert_eq!(norm(&read, 106, 116, "AGx7", 2), None);
    }

    #[test]
    fn rejects_multi_class_and_malformed_motif_tokens() {
        assert_eq!(single_motif_class("ACCx3,CAx5", 3), None);
        assert_eq!(single_motif_class("TCx4;CTx52,AGx3", 2), None);
        assert_eq!(single_motif_class("AGx7garbage", 2), None);
        assert_eq!(single_motif_class("AGx0", 2), None);
        assert_eq!(single_motif_class("AGx7", 0), None);
        assert_eq!(single_motif_class("AGx7", 2), Some(b"AG".to_vec()));
        assert_eq!(single_motif_class("TCx4;CTx52", 2), Some(b"TC".to_vec()));
        let template = format!("TTTT{}{}TTTT", "ACC".repeat(10), "");
        assert_eq!(
            template_region_purity(template.as_bytes(), 0, 34, "ACCx3,CAx5", 3),
            0.0
        );
        let read = format!("TTTTT{}TTTTT", "ACC".repeat(15));
        assert_eq!(norm(&read, 20, 40, "ACCx3,CAx5", 3), None);
    }

    #[test]
    fn rejects_nan_thresholds_and_respects_adjustment_bounds() {
        let read = "TGCATATGTTAGAGAGAGAGAGAGACAGGGTTTGGGAGGCAAGG";
        // S09 short-read trim 18 -> 14 (diff 4 bp = 2 units).
        assert_eq!(norm(read, 10, 28, "AGx20", 2), Some(14));
        let nan = NormalizeConfig {
            min_overlap_frac: f64::NAN,
            ..NormalizeConfig::default()
        };
        assert_eq!(norm_cfg(read, 10, 28, "AGx20", 2, &nan), None);
        let max4 = NormalizeConfig {
            max_adjust: 4,
            ..NormalizeConfig::default()
        };
        assert_eq!(norm_cfg(read, 10, 28, "AGx20", 2, &max4), Some(14));
        let max3 = NormalizeConfig {
            max_adjust: 3,
            ..NormalizeConfig::default()
        };
        assert_eq!(norm_cfg(read, 10, 28, "AGx20", 2, &max3), None);
        let neg = NormalizeConfig {
            max_adjust: -1,
            ..NormalizeConfig::default()
        };
        assert_eq!(norm_cfg(read, 10, 28, "AGx20", 2, &neg), None);
    }

    #[test]
    fn merges_more_than_41_fragmented_runs() {
        let core = "AGAGT".repeat(45);
        let read = format!("{}{}{}", "T".repeat(10), core, "T".repeat(10));
        let cfg = NormalizeConfig {
            min_adjust_units: 0,
            ..NormalizeConfig::default()
        };
        let l = 10i64;
        let r = 10 + core.len() as i64;
        // 45 runs of AG*2 separated by single T's: span = 44*5 + 4 = 224.
        assert_eq!(norm_cfg(&read, l, r, "AGx2", 2, &cfg), Some(224));
    }

    #[test]
    fn template_purity_exact_for_rotation_class_and_interruption() {
        let tmpl = b"CCCGAGAGAGAGACCC";
        assert_eq!(template_region_purity(tmpl, 3, 13, "AGx5", 2), 1.0);
        let interrupted = b"CCCGAGACAGAGACCC";
        let p = template_region_purity(interrupted, 3, 13, "AGx5", 2);
        assert!(p > 0.5 && p < 0.98, "unexpected interrupted purity {p}");
        let rot = b"CCCTCTCTCTCTCC";
        assert_eq!(template_region_purity(rot, 3, 11, "TCx4;CTx4", 2), 1.0);
    }
}

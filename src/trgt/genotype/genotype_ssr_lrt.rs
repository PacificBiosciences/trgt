//! SSR genotyping by likelihood-ratio test (`ssr-lrt`).
//!
//! Layer B of the layered genotyping scheme: compare a single-allele model
//! against a two-allele mixture model, both convolved with the per-read
//! sequencing error kernel `P(observed CN | true CN)` measured on PCR-free
//! samples. Reads are i.i.d. given their source allele, so the likelihood
//! ratio test is well-defined.
//!
//! - `ll1 = max_c1 Σ_k n_k log P(o_k | c1)`
//! - `ll2(w) = Σ_k n_k log[(1-w) P(o_k | c1) + w P(o_k | c2)]`, `w ∈ [0, 0.5]`
//!
//! Each term of `ll2` is the log of an affine function of `w` with positive
//! coefficients, hence `ll2` is concave: the maximum is found exactly with
//! golden-section search, and the 95% profile-likelihood CI of `w` is a
//! contiguous interval obtained by bisection.

use super::{
    genotype_ssr::{candidate_set, consensus_alleles, get_ci, get_cn_hist, log_p_matrix},
    ssr_error_model::SsrErrorModel,
    Gt, TrSize,
};
use crate::utils::Ploidy;

/// Chi-square (df=1) 95% quantile for the profile-likelihood CI of `w`.
const CHI2_1_95: f64 = 3.841458820694124;

/// LR below this is compatible with a single allele (homozygous).
pub const LR_HOM_MAX: f64 = 30.0;
/// LR above this (together with the CI bound) supports a second allele.
pub const LR_HET_MIN: f64 = 120.0;
/// Homozygous when the minor fraction CI upper bound stays below this.
pub const W_CI_HOM_MAX: f64 = 0.04;
/// Heterozygous when the minor fraction CI lower bound exceeds this.
pub const W_CI_HET_MIN: f64 = 0.32;
/// Coverage below this is treated as no signal.
pub const MIN_SIGNAL_READS: usize = 30;

/// Upper bound of the minor-allele fraction `w`.
const W_MAX: f64 = 0.5;
/// Golden-section convergence tolerance for `w`.
const W_TOLERANCE: f64 = 1e-6;
/// Bisection iterations for the profile-likelihood CI bounds.
const CI_ITERATIONS: usize = 60;

/// Decision status produced by the LRT.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SsrLrtStatus {
    /// Decisive homozygous/heterozygous call (or haploid ML).
    Normal,
    /// Gray zone: neither homozygous nor heterozygous thresholds met.
    Review,
    /// Too few reads to genotype.
    NoSignal,
}

/// LRT genotyping. Returns the genotype, consensus allele sequences, a
/// per-read allele classification (0/1, empty for no signal) and the status.
pub fn genotype(
    ploidy: Ploidy,
    seqs: &[&[u8]],
    motif: &[u8],
    model: &SsrErrorModel,
) -> (Gt, Vec<Vec<u8>>, Vec<i32>, SsrLrtStatus) {
    match ploidy {
        Ploidy::Zero => panic!("Can't genotype repeats of zero ploidy"),
        Ploidy::One => {
            let (gt, alleles) = haploid(ploidy, seqs, motif, model);
            let classifications = vec![0; seqs.len()];
            (gt, alleles, classifications, SsrLrtStatus::Normal)
        }
        Ploidy::Two => diploid(seqs, motif, model),
    }
}

/// Haploid ML: the single-allele model only.
fn haploid(
    ploidy: Ploidy,
    seqs: &[&[u8]],
    motif: &[u8],
    model: &SsrErrorModel,
) -> (Gt, Vec<Vec<u8>>) {
    let motif_len = motif.len();
    let obs: Vec<usize> = seqs.iter().map(|seq| seq.len() / motif_len).collect();
    let (unique_cns, cn_counts) = get_cn_hist(&obs);
    let candidates = candidate_set(&unique_cns, &cn_counts);
    let matrix = log_p_matrix(&candidates, &unique_cns, motif, model);

    let mut best = (f64::NEG_INFINITY, candidates[0]);
    for (row, &cn) in matrix.iter().zip(candidates.iter()) {
        let ll = weighted_ll(row, &cn_counts);
        if ll > best.0 {
            best = (ll, cn);
        }
    }
    let best_cn = best.1;

    let min_len = unique_cns.iter().min().unwrap() * motif_len;
    let max_len = unique_cns.iter().max().unwrap() * motif_len;
    let gt = Gt::from(TrSize::new(best_cn * motif_len, (min_len, max_len)));
    let alleles = consensus_alleles(ploidy, seqs, &[best_cn * motif_len]);
    (gt, alleles)
}

/// Diploid LRT genotyping with the homozygous/heterozygous/review table.
fn diploid(
    seqs: &[&[u8]],
    motif: &[u8],
    model: &SsrErrorModel,
) -> (Gt, Vec<Vec<u8>>, Vec<i32>, SsrLrtStatus) {
    let motif_len = motif.len();
    let obs: Vec<usize> = seqs.iter().map(|seq| seq.len() / motif_len).collect();
    let (unique_cns, cn_counts) = get_cn_hist(&obs);
    let candidates = candidate_set(&unique_cns, &cn_counts);
    let matrix = log_p_matrix(&candidates, &unique_cns, motif, model);
    let coverage: usize = cn_counts.iter().sum();

    if coverage < MIN_SIGNAL_READS {
        return (Gt::new(), Vec::new(), Vec::new(), SsrLrtStatus::NoSignal);
    }

    // Single-allele model: best candidate by weighted log-likelihood.
    let mut best_c1 = 0;
    let mut ll1 = f64::NEG_INFINITY;
    for (ci, row) in matrix.iter().enumerate() {
        let ll = weighted_ll(row, &cn_counts);
        if ll > ll1 {
            ll1 = ll;
            best_c1 = ci;
        }
    }

    // Two-allele model: search the minor allele and fit `w`. The mixture is
    // bounded above by the per-site max component, enabling pruning.
    let mut best: Option<TwoAlleleFit> = None;
    for (ci2, row2) in matrix.iter().enumerate() {
        if ci2 == best_c1 {
            continue;
        }
        if let Some(ref fit) = best {
            let ub: f64 = matrix[best_c1]
                .iter()
                .zip(row2.iter())
                .zip(cn_counts.iter())
                .map(|((&lp1, &lp2), &n)| n as f64 * lp1.max(lp2))
                .sum();
            if ub <= fit.ll2 {
                continue;
            }
        }
        let (w, ll2) = fit_w(&matrix[best_c1], row2, &cn_counts);
        if best.as_ref().is_none_or(|f| ll2 > f.ll2) {
            best = Some(TwoAlleleFit { c2: ci2, w, ll2 });
        }
    }

    let major_cn = candidates[best_c1];
    let fit = best;
    let (minor_c2, w, ll2, ci) = match fit {
        None => (None::<usize>, 0.0, ll1, (0.0, 0.0)),
        Some(f) => {
            let ci = profile_ci(&matrix[best_c1], &matrix[f.c2], &cn_counts, f.w, f.ll2);
            (Some(f.c2), f.w, f.ll2, ci)
        }
    };
    let minor_cn = minor_c2.map(|i| candidates[i]).unwrap_or(major_cn);
    let lp_major = &matrix[best_c1];
    let lp_minor = minor_c2.map(|i| &matrix[i]).unwrap_or(lp_major);
    let lr = 2.0 * (ll2 - ll1);

    let is_hom = lr < LR_HOM_MAX || ci.1 < W_CI_HOM_MAX;
    let is_het = !is_hom && lr >= LR_HET_MIN && ci.0 > W_CI_HET_MIN;
    let status = if is_hom || is_het {
        SsrLrtStatus::Normal
    } else {
        SsrLrtStatus::Review
    };

    // Homozygous: output the major allele twice, regardless of which minor
    // candidate the search landed on. Otherwise sort alleles by size and
    // remap the read classification to sorted order.
    let (short_cn, long_cn) = if is_hom {
        (major_cn, major_cn)
    } else if major_cn <= minor_cn {
        (major_cn, minor_cn)
    } else {
        (minor_cn, major_cn)
    };
    let hom = is_hom;
    let (short_ci, long_ci) = get_ci((short_cn, long_cn), &unique_cns, motif_len);
    let gt = if hom {
        Gt::from([
            TrSize::new(short_cn * motif_len, short_ci),
            TrSize::new(short_cn * motif_len, short_ci),
        ])
    } else {
        Gt::from([
            TrSize::new(short_cn * motif_len, short_ci),
            TrSize::new(long_cn * motif_len, long_ci),
        ])
    };

    let alleles = consensus_alleles(
        Ploidy::Two,
        seqs,
        &[short_cn * motif_len, long_cn * motif_len],
    );

    // Per-read classification by posterior responsibility. Reads from the
    // major allele (weight 1-w) vs the minor allele (weight w); indices are
    // remapped to the size-sorted allele order.
    let (cls_major, cls_minor) = if hom || major_cn < minor_cn {
        (0, 1)
    } else {
        (1, 0)
    };
    let classifications: Vec<i32> = obs
        .iter()
        .map(|&o| {
            let k = unique_cns.iter().position(|&u| u == o).unwrap();
            let s_major = (1.0 - w).ln() + lp_major[k];
            let s_minor = w.ln() + lp_minor[k];
            if s_minor > s_major {
                cls_minor
            } else {
                cls_major
            }
        })
        .collect();

    (gt, alleles, classifications, status)
}

struct TwoAlleleFit {
    c2: usize,
    w: f64,
    ll2: f64,
}

fn weighted_ll(row: &[f64], counts: &[usize]) -> f64 {
    row.iter()
        .zip(counts.iter())
        .map(|(&lp, &n)| n as f64 * lp)
        .sum()
}

/// `ll2(w) = Σ_k n_k log[(1-w) e^{lp1_k} + w e^{lp2_k}]` with log-sum-exp.
fn ll2_at(lp1: &[f64], lp2: &[f64], counts: &[usize], w: f64) -> f64 {
    lp1.iter()
        .zip(lp2.iter())
        .zip(counts.iter())
        .map(|((&a, &b), &n)| {
            let m = a.max(b);
            let mix = m + ((1.0 - w) * (a - m).exp() + w * (b - m).exp()).ln();
            n as f64 * mix
        })
        .sum()
}

/// Golden-section maximum of the concave `ll2` over `w ∈ [0, W_MAX]`.
fn fit_w(lp1: &[f64], lp2: &[f64], counts: &[usize]) -> (f64, f64) {
    let invphi = ((5.0f64).sqrt() - 1.0) / 2.0;
    let (mut lo, mut hi) = (0.0, W_MAX);
    let mut c = hi - invphi * (hi - lo);
    let mut d = lo + invphi * (hi - lo);
    let mut fc = ll2_at(lp1, lp2, counts, c);
    let mut fd = ll2_at(lp1, lp2, counts, d);
    while hi - lo > W_TOLERANCE {
        if fc >= fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - invphi * (hi - lo);
            fc = ll2_at(lp1, lp2, counts, c);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + invphi * (hi - lo);
            fd = ll2_at(lp1, lp2, counts, d);
        }
    }
    let w = (lo + hi) / 2.0;
    (w, ll2_at(lp1, lp2, counts, w))
}

/// Profile-likelihood CI of `w`: the set
/// `{w : 2(ll2* - ll2(w)) < CHI2_1_95}`, contiguous by concavity. Bisection
/// from `w_hat` outward; one-sided when `w_hat` sits on a boundary.
fn profile_ci(lp1: &[f64], lp2: &[f64], counts: &[usize], w_hat: f64, ll2_star: f64) -> (f64, f64) {
    let prof = |w: f64| 2.0 * (ll2_star - ll2_at(lp1, lp2, counts, w));
    // prof rises away from w_hat: on [0, w_hat] it starts above the
    // threshold at lo=0 (falling toward w_hat); on [w_hat, W_MAX] it ends
    // above the threshold at hi=W_MAX (rising away from w_hat).
    let lower = if prof(0.0) < CHI2_1_95 {
        0.0
    } else {
        bisect(0.0, w_hat, &prof, false)
    };
    let upper = if prof(W_MAX) < CHI2_1_95 {
        W_MAX
    } else {
        bisect(w_hat, W_MAX, &prof, true)
    };
    (lower, upper)
}

/// Bisect the crossing `prof(w) == CHI2_1_95` in `[lo, hi]`, where the
/// profile is monotonic: `rising = false` means prof is above the threshold
/// at `lo` and below at `hi` (lower CI bound); `rising = true` means below
/// at `lo` and above at `hi` (upper CI bound).
fn bisect(lo: f64, hi: f64, prof: &dyn Fn(f64) -> f64, rising: bool) -> f64 {
    let (mut lo, mut hi) = (lo, hi);
    for _ in 0..CI_ITERATIONS {
        let mid = (lo + hi) / 2.0;
        // `above == rising` puts `mid` beyond the crossing, so shrink from
        // that side; otherwise shrink from the other side.
        if (prof(mid) > CHI2_1_95) == rising {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    (lo + hi) / 2.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn motif() -> Vec<u8> {
        b"CAG".to_vec()
    }

    fn repeat(cn: usize, motif: &[u8]) -> Vec<u8> {
        (0..cn * motif.len())
            .map(|i| motif[i % motif.len()])
            .collect()
    }

    fn default_with_peak(peak: f64) -> SsrErrorModel {
        let mut csv = String::from(
            "motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\tratio_within_motif_tag\tratio_within_motif\tratio\n",
        );
        for cn in 1..=40usize {
            for called in [cn, cn + 1, cn - 1] {
                let p = if called == cn {
                    peak
                } else {
                    (1.0 - peak) / 2.0
                };
                csv.push_str(&format!(
                    "(CAG){}\t{}\tCAG\t{}\t{}\tpure\t{}\t{}\t{}\t{}\n",
                    cn, cn, cn, called, 1000, p, p, p
                ));
            }
        }
        SsrErrorModel::from_csv(Cursor::new(csv)).unwrap()
    }

    fn clean_model() -> SsrErrorModel {
        default_with_peak(0.999999)
    }

    fn seqs_of(cns: &[usize], motif: &[u8]) -> Vec<Vec<u8>> {
        cns.iter().map(|&cn| repeat(cn, motif)).collect()
    }

    // ---------- decision table ----------

    #[test]
    fn homozygous_data_calls_homozygous() {
        let motif = motif();
        let seqs = seqs_of(&[10; 40], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, alleles, cls, status) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(status, SsrLrtStatus::Normal);
        assert_eq!(gt.len(), 2);
        assert_eq!(gt[0].size, 30);
        assert_eq!(gt[1].size, 30);
        assert_eq!(alleles[0], alleles[1]);
        assert_eq!(cls, vec![0; 40]);
    }

    #[test]
    fn balanced_het_calls_heterozygous() {
        let motif = motif();
        let cns: Vec<usize> = std::iter::repeat(10)
            .take(20)
            .chain(std::iter::repeat(20).take(20))
            .collect();
        let seqs = seqs_of(&cns, &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, alleles, cls, status) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(status, SsrLrtStatus::Normal);
        assert_eq!(gt[0].size, 30);
        assert_eq!(gt[1].size, 60);
        // Consensus alleles must follow the reported sizes (bp, not copies).
        assert_eq!(alleles[0].len(), 30);
        assert_eq!(alleles[1].len(), 60);
        assert_eq!(cls.len(), cns.len());
        // Sorted by size: cn=10 reads -> 0, cn=20 reads -> 1.
        for (cls, &cn) in cls.iter().zip(cns.iter()) {
            assert_eq!(*cls, if cn == 10 { 0 } else { 1 });
        }
    }

    #[test]
    fn low_coverage_is_no_signal() {
        let motif = motif();
        let seqs = seqs_of(&[10, 10, 10], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, alleles, cls, status) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(status, SsrLrtStatus::NoSignal);
        assert_eq!(gt.len(), 0);
        assert!(alleles.is_empty());
        assert!(cls.is_empty());
    }

    #[test]
    fn imbalanced_minor_is_review() {
        // Minor fraction 5/40 = 0.125: far above the clean-model noise floor
        // (LR well over 120), but far below the 0.32 heterozygous CI lower
        // bound → gray zone.
        let cns: Vec<usize> = std::iter::repeat(10)
            .take(35)
            .chain(std::iter::repeat(20).take(5))
            .collect();
        let seqs = seqs_of(&cns, &motif());
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (_, _, _, status) = genotype(Ploidy::Two, &refs, &motif(), &clean_model());
        assert_eq!(status, SsrLrtStatus::Review);
    }

    // ---------- likelihood internals ----------

    #[test]
    fn ll2_is_concave_in_w() {
        let lp1 = vec![0.0, -0.5, -2.0];
        let lp2 = vec![-2.0, -0.2, -0.1];
        let counts = [10, 20, 5];
        let f = |w: f64| ll2_at(&lp1, &lp2, &counts, w);
        // Midpoint value dominates the chord endpoints for a concave function.
        for i in 1..100 {
            let a = i as f64 / 100.0 * W_MAX;
            let b = (i + 1) as f64 / 100.0 * W_MAX;
            let c = (a + b) / 2.0;
            assert!(
                f(c) >= (f(a) + f(b)) / 2.0 - 1e-9,
                "concavity violated at {a}..{b}"
            );
        }
    }

    #[test]
    fn fit_w_finds_grid_maximum() {
        // Mixture with known optimum at w = 0.3 (70:30 split).
        let lp1 = vec![0.0, -5.0];
        let lp2 = vec![-5.0, 0.0];
        let counts = [70usize, 30];
        let (w, ll2) = fit_w(&lp1, &lp2, &counts);
        assert!((w - 0.3).abs() < 0.01, "w = {w}");
        assert!(ll2 >= ll2_at(&lp1, &lp2, &counts, w));
    }

    #[test]
    fn profile_ci_covers_w_hat_and_is_contiguous() {
        let lp1 = vec![0.0, -5.0];
        let lp2 = vec![-5.0, 0.0];
        let counts = [70usize, 30];
        let (w_hat, ll2_star) = fit_w(&lp1, &lp2, &counts);
        let (lo, hi) = profile_ci(&lp1, &lp2, &counts, w_hat, ll2_star);
        assert!(lo <= w_hat && w_hat <= hi);
        // CI is inside the feasible domain.
        assert!((0.0..=W_MAX).contains(&lo) && (0.0..=W_MAX).contains(&hi));
        // Analytic check: g(w) = 70 ln(1-w) + 30 ln(w); the roots of
        // 2(g(0.3) - g(w)) = CHI2 are near 0.22 (lower) and 0.40 (upper).
        assert!(lo > 0.15 && lo < 0.28, "lo = {lo}");
        assert!(hi > 0.35 && hi < 0.45, "hi = {hi}");
        // Just outside the bounds the statistic exceeds the threshold, and
        // just inside it stays below.
        let prof = |w: f64| 2.0 * (ll2_star - ll2_at(&lp1, &lp2, &counts, w));
        assert!(prof(lo - 1e-4) > CHI2_1_95);
        assert!(prof(lo + 1e-4) < CHI2_1_95);
        assert!(prof(hi - 1e-4) < CHI2_1_95);
        assert!(prof(hi + 1e-4) > CHI2_1_95);
    }

    #[test]
    fn profile_ci_upper_bound_is_not_pinned_to_w_max() {
        // Regression: the upper-bound bisection previously used the update
        // rule of the falling orientation and converged to W_MAX whenever
        // prof(W_MAX) exceeded the threshold. For a 90:10 split the true
        // upper root is well below 0.5.
        let lp1 = vec![0.0, -5.0];
        let lp2 = vec![-5.0, 0.0];
        let counts = [90usize, 10];
        let (w_hat, ll2_star) = fit_w(&lp1, &lp2, &counts);
        assert!((w_hat - 0.1).abs() < 0.01);
        let (lo, hi) = profile_ci(&lp1, &lp2, &counts, w_hat, ll2_star);
        assert!(
            hi < 0.4,
            "upper CI bound = {hi} (must not be pinned to W_MAX)"
        );
        assert!(lo < w_hat);
    }

    #[test]
    fn lrt_scales_to_many_distinct_copy_numbers() {
        let motif = motif();
        // 500 reads spread over 200 distinct copy numbers around cn=50.
        let mut cns = Vec::new();
        for i in 0..500usize {
            cns.push(20 + (i * 7919) % 200);
        }
        let seqs = seqs_of(&cns, &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let start = std::time::Instant::now();
        let (gt, _, _, _) = genotype(Ploidy::Two, &refs, &motif, &clean_model());
        assert!(start.elapsed().as_secs() < 10, "ssr-lrt too slow");
        assert_eq!(gt.len(), 2);
    }
}

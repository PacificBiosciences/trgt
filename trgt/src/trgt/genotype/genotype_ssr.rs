use super::{consensus, ssr_error_model::SsrErrorModel, Gt, TrSize};
use crate::utils::Ploidy;
use arrayvec::ArrayVec;
use itertools::Itertools;

/// Strict purity threshold: a read is kept only if its TR segment is a
/// perfect periodic repetition of the motif (match rate 1.0).
pub const PURITY_THRESHOLD: f64 = 1.0;

/// Strict coverage threshold: the anchored segment must span the whole TR
/// segment of the read (coverage 1.0).
pub const COVERAGE_THRESHOLD: f64 = 1.0;

/// Minimum number of clean reads required before ML genotyping is attempted;
/// below this the caller should fall back to the size genotyper.
pub const MIN_CLEAN_READS: usize = 3;

/// Lower bound for the diploid mixture weight of the short allele.
pub const ALPHA_MIN: f64 = 0.1;

/// Grid step used to optimize the diploid mixture weight.
pub const ALPHA_STEP: f64 = 0.05;

/// Upper bound on the number of candidate allele copy numbers. When more
/// distinct copy numbers are observed (deep/mosaic samples), only the most
/// supported ones (plus their +/-1 neighbors) are kept.
pub const MAX_CANDIDATES: usize = 128;

/// Floor applied to error model probabilities before taking logarithms.
pub(crate) const LOG_EPSILON: f64 = 1e-12;

/// Strict purity check (string scan, no HMM): `seq` must be a perfect
/// periodic repetition of `motif` starting at any rotation phase, with a
/// length that is an exact multiple of the motif length.
///
/// Returns `Some(copy number)` for pure reads and `None` otherwise. With the
/// default strict thresholds (1.0), any mismatch or indel makes the read
/// impure.
pub fn is_pure_ssr(seq: &[u8], motif: &[u8]) -> Option<usize> {
    let l = motif.len();
    if l == 0 || seq.len() < l || seq.len() % l != 0 {
        return None;
    }

    // Locate the rotation offset of the motif that matches the first block.
    let offset = (0..l).find(|&o| (0..l).all(|i| seq[i] == motif[(o + i) % l]))?;

    // Verify the entire sequence against the periodic pattern.
    if seq
        .iter()
        .enumerate()
        .all(|(i, &b)| b == motif[(offset + i) % l])
    {
        Some(seq.len() / l)
    } else {
        None
    }
}

/// Maximum-likelihood SSR genotyping from already-filtered pure reads.
///
/// `seqs` must contain only reads that passed `is_pure_ssr` for `motif`, so
/// every copy number is exact (`seq.len() / motif.len()`).
pub fn genotype(
    ploidy: Ploidy,
    seqs: &[&[u8]],
    motif: &[u8],
    model: &SsrErrorModel,
) -> (Gt, Vec<Vec<u8>>, Vec<i32>) {
    let motif_len = motif.len();
    let obs: Vec<usize> = seqs.iter().map(|seq| seq.len() / motif_len).collect();
    let (unique_cns, cn_counts) = get_cn_hist(&obs);
    let candidates = candidate_set(&unique_cns, &cn_counts);

    let gt = match ploidy {
        Ploidy::Zero => panic!("Can't genotype repeats of zero ploidy"),
        Ploidy::One => haploid_ml(&unique_cns, &cn_counts, &candidates, motif, model),
        Ploidy::Two => diploid_ml(&unique_cns, &cn_counts, &candidates, motif, model),
    };

    let alleles = consensus_alleles(ploidy, seqs, &gt.iter().map(|a| a.size).collect::<Vec<_>>());

    let classifications = classify_by_length(seqs, &alleles);

    (gt, alleles, classifications)
}

/// Build consensus allele sequences for the given allele sizes, repairing
/// low-support consensuses against their size groups and duplicating the
/// single allele for diploid homozygotes.
pub(crate) fn consensus_alleles(
    ploidy: Ploidy,
    seqs: &[&[u8]],
    allele_lens: &[usize],
) -> Vec<Vec<u8>> {
    let allele_lens: ArrayVec<usize, 2> = allele_lens.iter().copied().collect();
    let (unique_seqs, seq_counts) = super::genotype_size::get_seq_hist(seqs.to_owned());
    let alleles = consensus::get_consensus(&allele_lens, &unique_seqs, &seq_counts);
    let groups = super::genotype_size::split(allele_lens, &unique_seqs, &seq_counts);

    let mut fixed_alleles = Vec::new();
    for (index, allele) in alleles.iter().enumerate() {
        let group_seqs = &groups[index].0;
        let group_counts = &groups[index].1;

        let coverage = group_counts.iter().sum::<usize>();
        let reference_count = group_seqs
            .iter()
            .zip(group_counts)
            .find(|rec| *rec.0 == allele)
            .map(|rec| *rec.1)
            .unwrap_or(0);

        let fixed_allele = if 2 * reference_count >= coverage {
            allele.to_vec()
        } else {
            let aligns = crate::utils::align(allele, group_seqs);
            consensus::repair_consensus(allele, group_seqs, &aligns)
        };
        fixed_alleles.push(fixed_allele);
    }
    let mut alleles = fixed_alleles;

    if ploidy == Ploidy::Two && alleles.len() == 1 {
        alleles.push(alleles[0].clone());
    }
    alleles
}

pub(crate) fn get_cn_hist(cns: &[usize]) -> (Vec<usize>, Vec<usize>) {
    let sorted = cns.iter().sorted().copied().collect_vec();
    let mut unique = Vec::new();
    let mut counts = Vec::new();
    for (cn, group) in &sorted.into_iter().chunk_by(|cn| *cn) {
        unique.push(cn);
        counts.push(group.count());
    }
    (unique, counts)
}

/// Candidate allele copy numbers: observed values plus their +/-1 neighbors,
/// truncated at >= 1. When many distinct copy numbers are observed, only the
/// most supported ones (and their neighbors) are considered; the truncation
/// is reported with a warning.
pub(crate) fn candidate_set(unique_cns: &[usize], cn_counts: &[usize]) -> Vec<usize> {
    let mut entries: Vec<(usize, usize)> = unique_cns
        .iter()
        .zip(cn_counts)
        .map(|(&cn, &count)| (cn, count))
        .collect();
    entries.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut truncated = false;
    if entries.len() > MAX_CANDIDATES {
        entries.truncate(MAX_CANDIDATES);
        truncated = true;
    }

    let mut candidates: Vec<usize> = entries
        .iter()
        .flat_map(|&(cn, _)| [cn.saturating_sub(1).max(1), cn, cn + 1])
        .filter(|&cn| cn >= 1)
        .sorted()
        .dedup()
        .collect();
    if candidates.is_empty() {
        candidates.push(1);
    }
    if truncated {
        log::warn!(
            "ssr genotyper: more than {} distinct copy numbers observed; \
             considering only the most supported candidates",
            MAX_CANDIDATES
        );
    }
    candidates
}

fn log_p(model: &SsrErrorModel, motif: &[u8], true_cn: usize, obs_cn: usize) -> f64 {
    model
        .p_obs(motif, true_cn, obs_cn as i64)
        .max(LOG_EPSILON)
        .ln()
}

/// Precomputes log P(obs | c) for every candidate allele copy number.
pub(crate) fn log_p_matrix(
    candidates: &[usize],
    unique_cns: &[usize],
    motif: &[u8],
    model: &SsrErrorModel,
) -> Vec<Vec<f64>> {
    candidates
        .iter()
        .map(|&c| {
            unique_cns
                .iter()
                .map(|&o| log_p(model, motif, c, o))
                .collect()
        })
        .collect()
}

fn haploid_ml(
    unique_cns: &[usize],
    cn_counts: &[usize],
    candidates: &[usize],
    motif: &[u8],
    model: &SsrErrorModel,
) -> Gt {
    let matrix = log_p_matrix(candidates, unique_cns, motif, model);

    let mut best: Option<(f64, usize)> = None;
    for (ci, &c) in candidates.iter().enumerate() {
        let ll: f64 = unique_cns
            .iter()
            .zip(cn_counts)
            .zip(matrix[ci].iter())
            .map(|((_, &m), &lp)| m as f64 * lp)
            .sum();
        if best.is_none_or(|(best_ll, _)| ll > best_ll) {
            best = Some((ll, c));
        }
    }

    let best_cn = best.unwrap().1;
    let min_len = unique_cns.iter().min().unwrap() * motif.len();
    let max_len = unique_cns.iter().max().unwrap() * motif.len();

    Gt::from(TrSize::new(best_cn * motif.len(), (min_len, max_len)))
}

fn diploid_ml(
    unique_cns: &[usize],
    cn_counts: &[usize],
    candidates: &[usize],
    motif: &[u8],
    model: &SsrErrorModel,
) -> Gt {
    let motif_len = motif.len();
    let matrix = log_p_matrix(candidates, unique_cns, motif, model);
    let coverage: usize = cn_counts.iter().sum();

    // Mixture weight grid for the short allele; both alleles keep weight
    // >= ALPHA_MIN (alpha ranges over [ALPHA_MIN, 1 - ALPHA_MIN]).
    let alphas: Vec<f64> = (0..)
        .map(|i| ALPHA_MIN + i as f64 * ALPHA_STEP)
        .take_while(|&a| a <= 1.0 - ALPHA_MIN + 1e-9)
        .collect();

    let mut best: Option<(f64, usize, usize, f64)> = None;
    for i in 0..candidates.len() {
        for j in i..candidates.len() {
            // Upper bound for this pair: the mixture is at most the larger
            // component for every observation. Pairs whose bound cannot beat
            // the current best are skipped without touching the alpha grid.
            if let Some((best_ll, _, _, _)) = &best {
                let ub: f64 = unique_cns
                    .iter()
                    .zip(cn_counts)
                    .zip(matrix[i].iter().zip(matrix[j].iter()))
                    .map(|((_, &m), (&lp1, &lp2))| m as f64 * lp1.max(lp2))
                    .sum();
                if ub <= *best_ll {
                    continue;
                }
            }

            let (c1, c2) = (candidates[i], candidates[j]);
            let (ll, alpha) = if c1 == c2 {
                let ll: f64 = unique_cns
                    .iter()
                    .zip(cn_counts)
                    .zip(matrix[i].iter())
                    .map(|((_, &m), &lp)| m as f64 * lp)
                    .sum();
                (ll, 1.0)
            } else {
                let mut pair_best: Option<(f64, f64)> = None;
                for &alpha in &alphas {
                    let ll: f64 = unique_cns
                        .iter()
                        .zip(cn_counts)
                        .zip(matrix[i].iter().zip(matrix[j].iter()))
                        .map(|((_, &m), (&lp1, &lp2))| {
                            m as f64
                                * (alpha * lp1.exp() + (1.0 - alpha) * lp2.exp()).ln()
                        })
                        .sum();
                    if pair_best.is_none_or(|(best_ll, _)| ll > best_ll) {
                        pair_best = Some((ll, alpha));
                    }
                }
                pair_best.unwrap()
            };

            if best.is_none_or(|(best_ll, _, _, _)| ll > best_ll) {
                best = Some((ll, c1, c2, alpha));
            }
        }
    }

    let (_, mut short_cn, mut long_cn, best_alpha) = best.unwrap();
    if short_cn > long_cn {
        std::mem::swap(&mut short_cn, &mut long_cn);
    }
    log::debug!(
        "ssr genotyper: best diploid ML pair ({}, {}) with allele balance {:.2}",
        short_cn,
        long_cn,
        best_alpha
    );

    // Reclassify as homozygous when the observed length range is tiny and
    // most reads support one size (mirrors genotype_size::diploid).
    if short_cn != long_cn {
        let (top_idx, _) = cn_counts
            .iter()
            .enumerate()
            .max_by_key(|(_, count)| **count)
            .unwrap();
        let top_frac = cn_counts[top_idx] as f64 / coverage as f64;
        let min_len = unique_cns.iter().min().unwrap() * motif_len;
        let max_len = unique_cns.iter().max().unwrap() * motif_len;
        let range = max_len - min_len;

        if top_frac > 0.60 && range <= 6 {
            short_cn = unique_cns[top_idx];
            long_cn = unique_cns[top_idx];
        }
    }

    let (short_ci, long_ci) = get_ci(
        (short_cn, long_cn),
        unique_cns,
        motif_len,
    );

    let short_allele = TrSize::new(short_cn * motif_len, short_ci);
    let long_allele = TrSize::new(long_cn * motif_len, long_ci);

    let _ = best_alpha; // retained for diagnostics/logging by callers
    Gt::from([short_allele, long_allele])
}

pub(crate) fn get_ci(
    gt: (usize, usize),
    unique_cns: &[usize],
    motif_len: usize,
) -> ((usize, usize), (usize, usize)) {
    let (short_cn, long_cn) = gt;
    let mut short_ci = (short_cn * motif_len, short_cn * motif_len);
    let mut long_ci = (long_cn * motif_len, long_cn * motif_len);

    for &cn in unique_cns {
        let len = cn * motif_len;
        if len.abs_diff(short_cn * motif_len) <= len.abs_diff(long_cn * motif_len) {
            short_ci = (short_ci.0.min(len), short_ci.1.max(len));
        } else {
            long_ci = (long_ci.0.min(len), long_ci.1.max(len));
        }
    }

    (short_ci, long_ci)
}

/// Assigns each read to the nearest allele by length; ties alternate between
/// alleles (same convention as genotype_size).
fn classify_by_length(seqs: &[&[u8]], alleles: &[Vec<u8>]) -> Vec<i32> {
    if alleles.len() != 2 {
        return vec![0; seqs.len()];
    }

    let mut classifications = vec![0_i32; seqs.len()];
    let mut tie_breaker = 1;
    for (seq, classification) in seqs.iter().zip(classifications.iter_mut()) {
        let diff1 = seq.len().abs_diff(alleles[0].len());
        let diff2 = seq.len().abs_diff(alleles[1].len());
        *classification = match diff1.cmp(&diff2) {
            std::cmp::Ordering::Less => 0,
            std::cmp::Ordering::Greater => 1,
            std::cmp::Ordering::Equal => {
                tie_breaker = (tie_breaker + 1) % 2;
                tie_breaker
            }
        };
    }
    classifications
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn motif() -> Vec<u8> {
        b"CAG".to_vec()
    }

    fn repeat(cn: usize, phase: usize, motif: &[u8]) -> Vec<u8> {
        let l = motif.len();
        (0..cn * l).map(|i| motif[(i + phase) % l]).collect()
    }

    // ---------- is_pure_ssr ----------

    #[test]
    fn pure_repeat_from_any_phase_is_accepted() {
        let motif = motif();
        for phase in 0..3 {
            for cn in [3usize, 5, 10] {
                let seq = repeat(cn, phase, &motif);
                assert_eq!(is_pure_ssr(&seq, &motif), Some(cn), "phase {phase} cn {cn}");
            }
        }
    }

    #[test]
    fn impure_reads_are_rejected() {
        let motif = motif();

        // Single mismatch
        let mut seq = repeat(5, 0, &motif);
        seq[4] = b'T';
        assert_eq!(is_pure_ssr(&seq, &motif), None);

        // Periodic but different unit (GCG vs CAG rotations)
        let seq = b"GCGCGCGCGC".to_vec();
        assert_eq!(is_pure_ssr(&seq, &motif), None);

        // Partial unit at the end
        let seq = repeat(5, 0, &motif);
        let seq = &seq[..seq.len() - 1];
        assert_eq!(is_pure_ssr(seq, &motif), None);

        // Too short / empty
        assert_eq!(is_pure_ssr(b"CA", &motif), None);
        assert_eq!(is_pure_ssr(b"", &motif), None);
    }

    #[test]
    fn mixed_motif_repeat_is_rejected() {
        let motif = motif();
        let mut seq = repeat(4, 0, &motif);
        seq.extend_from_slice(b"CCG");
        assert_eq!(is_pure_ssr(&seq, &motif), None);
    }

    // ---------- ML genotyping ----------

    fn clean_model() -> SsrErrorModel {
        // Nearly perfect model: sharp peak at k=0.
        default_with_peak(0.999999)
    }

    fn default_with_peak(peak: f64) -> SsrErrorModel {
        // Build via CSV is awkward for arbitrary peaks; use a file where
        // (CAG, cn) tables encode a sharp peak at k=0.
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

    fn seqs_of(cns: &[usize], motif: &[u8]) -> Vec<Vec<u8>> {
        cns.iter().map(|&cn| repeat(cn, 0, motif)).collect()
    }

    #[test]
    fn haploid_picks_dominant_copy_number() {
        let motif = motif();
        let seqs = seqs_of(&[10, 10, 10, 11, 11], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, alleles, _) = genotype(Ploidy::One, &refs, &motif, &clean_model());

        assert_eq!(gt.len(), 1);
        assert_eq!(gt[0].size, 30); // 10 * 3
        assert_eq!(alleles[0].len(), 30);
    }

    #[test]
    fn haploid_uses_default_model_fallback() {
        let motif = motif();
        let seqs = seqs_of(&[10, 10, 10, 10], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, _, _) = genotype(Ploidy::One, &refs, &motif, &SsrErrorModel::default());
        assert_eq!(gt[0].size, 30);
    }

    #[test]
    fn diploid_separates_two_alleles() {
        let motif = motif();
        let seqs = seqs_of(&[10, 10, 10, 20, 20, 20], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, alleles, classification) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(gt.len(), 2);
        assert_eq!(gt[0].size, 30);
        assert_eq!(gt[1].size, 60);
        assert_eq!(alleles.len(), 2);
        assert_eq!(classification, vec![0, 0, 0, 1, 1, 1]);
    }

    #[test]
    fn diploid_homozygous_collapses_to_one_allele() {
        let motif = motif();
        let seqs = seqs_of(&[10, 10, 10, 10, 10, 10], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, alleles, _) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(gt.len(), 2);
        assert_eq!(gt[0].size, 30);
        assert_eq!(gt[1].size, 30);
        assert_eq!(alleles.len(), 2);
        assert_eq!(alleles[0], alleles[1]);
    }

    #[test]
    fn diploid_handles_allele_imbalance() {
        let motif = motif();
        // 8 reads at cn=10, 2 reads at cn=20: fixed 1/2 weighting would
        // penalize the minor allele heavily.
        let seqs = seqs_of(&[10, 10, 10, 10, 10, 10, 10, 10, 20, 20], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, _, _) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(gt.len(), 2);
        assert_eq!(gt[0].size, 30);
        assert_eq!(gt[1].size, 60);
    }

    #[test]
    fn diploid_homo_rejudge_merges_close_sizes() {
        let motif = motif();
        // Observed lens: 30 (4x) and 33 (1x): range 3 <= 6, top_frac 0.8 > 0.6.
        let seqs = seqs_of(&[10, 10, 10, 10, 11], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, _, _) = genotype(Ploidy::Two, &refs, &motif, &clean_model());

        assert_eq!(gt[0].size, 30);
        assert_eq!(gt[1].size, 30);
    }

    #[test]
    fn candidates_include_neighbors() {
        let candidates = candidate_set(&[10, 20], &[3, 3]);
        assert_eq!(candidates, vec![9, 10, 11, 19, 20, 21]);
        let candidates = candidate_set(&[1], &[3]);
        assert_eq!(candidates, vec![1, 2]);
    }

    #[test]
    fn candidates_truncate_to_most_supported() {
        let unique: Vec<usize> = (1..=300).collect();
        let counts: Vec<usize> = vec![1; unique.len()];
        let candidates = candidate_set(&unique, &counts);
        assert!(candidates.len() <= 3 * MAX_CANDIDATES + 1);
        // Most supported cns (1..=128 with this tie-break) stay included.
        assert!(candidates.contains(&1));
        assert!(candidates.contains(&128));
        assert!(!candidates.contains(&300));
    }

    #[test]
    fn diploid_ml_scales_to_many_distinct_copy_numbers() {
        let motif = motif();
        // 500 reads spread over 200 distinct copy numbers around cn=50.
        let mut cns = Vec::new();
        for i in 0..500usize {
            cns.push(20 + (i * 7919) % 200);
        }
        let seqs = seqs_of(&cns, &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let start = std::time::Instant::now();
        let (gt, _, _) = genotype(Ploidy::Two, &refs, &motif, &clean_model());
        assert!(start.elapsed().as_secs() < 10, "diploid ML too slow");
        assert_eq!(gt.len(), 2);
    }

    #[test]
    fn ci_reflects_assigned_read_lengths() {
        let motif = motif();
        let seqs = seqs_of(&[10, 10, 20, 20], &motif);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (gt, _, _) = genotype(Ploidy::Two, &refs, &motif, &clean_model());
        assert_eq!(gt[0].ci, (30, 30));
        assert_eq!(gt[1].ci, (60, 60));
    }
}

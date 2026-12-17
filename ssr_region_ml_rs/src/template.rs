//! Deterministic template selection (S1).

use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TemplateParams {
    pub frac: f64,
    pub min_count: usize,
}

impl Default for TemplateParams {
    fn default() -> Self {
        Self {
            frac: 0.15,
            min_count: 5,
        }
    }
}

/// Choose the deterministic template sequence from a locus's reads.
///
/// Sequences are counted exactly. Those with `count >= max(min_count, frac *
/// max_count)` are candidates; the longest wins, ties broken by lexicographic
/// order. If none qualify, fall back to the most frequent sequences with the
/// same length/lexicographic tie-break.
pub fn pick_template(seqs: &[String], params: &TemplateParams) -> Option<String> {
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for seq in seqs {
        *counts.entry(seq.as_str()).or_insert(0) += 1;
    }
    let maxc = counts.values().copied().max()?;
    let thr = (params.frac * maxc as f64).max(params.min_count as f64);

    let mut best: Option<&str> = None;
    for (&seq, &count) in &counts {
        if (count as f64) >= thr {
            consider(&mut best, seq);
        }
    }
    if best.is_none() {
        for (&seq, &count) in &counts {
            if count == maxc {
                consider(&mut best, seq);
            }
        }
    }
    best.map(str::to_string)
}

fn consider<'a>(best: &mut Option<&'a str>, cand: &'a str) {
    let better = match best {
        None => true,
        Some(cur) => {
            let cand_len = cand.chars().count();
            let cur_len = cur.chars().count();
            cand_len > cur_len || (cand_len == cur_len && cand < *cur)
        }
    };
    if better {
        *best = Some(cand);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(seqs: &[&str]) -> Vec<String> {
        seqs.iter().map(|s| (*s).to_string()).collect()
    }

    fn params(frac: f64, min_count: usize) -> TemplateParams {
        TemplateParams { frac, min_count }
    }

    #[test]
    fn default_params() {
        let p = TemplateParams::default();
        assert_eq!(p.frac, 0.15);
        assert_eq!(p.min_count, 5);
    }

    #[test]
    fn fixture_cases_match_python() {
        let text = include_str!("../tests/fixtures/templates_cases.json");
        let cases: serde_json::Value = serde_json::from_str(text).unwrap();
        let cases = cases.as_array().unwrap();
        assert!(!cases.is_empty());
        for (idx, case) in cases.iter().enumerate() {
            let seqs: Vec<String> = case["seqs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_str().unwrap().to_string())
                .collect();
            let p = params(
                case["params"]["frac"].as_f64().unwrap(),
                case["params"]["min_count"].as_u64().unwrap() as usize,
            );
            let expected = case["expected"].as_str().map(str::to_string);
            assert_eq!(pick_template(&seqs, &p), expected, "fixture case {idx}");
        }
    }

    #[test]
    fn empty_input_returns_none() {
        assert_eq!(pick_template(&[], &TemplateParams::default()), None);
    }

    #[test]
    fn single_sequence() {
        assert_eq!(
            pick_template(&strings(&["ACGT"]), &TemplateParams::default()),
            Some("ACGT".to_string())
        );
    }

    #[test]
    fn tie_broken_lexicographically_smallest() {
        let seqs = strings(&["GG", "GG", "CC", "CC"]);
        assert_eq!(
            pick_template(&seqs, &params(0.15, 0)),
            Some("CC".to_string())
        );
    }

    #[test]
    fn longest_wins_over_higher_count_when_above_threshold() {
        // maxc = 4, thr = max(1, 0.5 * 4) = 2; "AAAA" has count 2 and is longer.
        let seqs = strings(&["AAA", "AAA", "AAA", "AAA", "AAAA", "AAAA"]);
        assert_eq!(
            pick_template(&seqs, &params(0.5, 1)),
            Some("AAAA".to_string())
        );
    }

    #[test]
    fn threshold_boundary_is_inclusive() {
        // frac * maxc = 0.25 * 8 = 2.0; count 2 qualifies.
        let seqs = strings(&[
            "AAA", "AAA", "AAA", "AAA", "AAA", "AAA", "AAA", "AAA", "AAAAAAAA", "AAAAAAAA",
        ]);
        assert_eq!(
            pick_template(&seqs, &params(0.25, 1)),
            Some("AAAAAAAA".to_string())
        );
    }

    #[test]
    fn low_depth_fallback_prefers_longest_then_lex() {
        // No sequence reaches min_count 5.
        let seqs = strings(&["TTTT", "AA"]);
        assert_eq!(
            pick_template(&seqs, &TemplateParams::default()),
            Some("TTTT".to_string())
        );

        let seqs = strings(&["GG", "CC"]);
        assert_eq!(
            pick_template(&seqs, &TemplateParams::default()),
            Some("CC".to_string())
        );

        // Fallback only considers sequences with the maximum count.
        let seqs = strings(&["TTTT", "CC", "CC"]);
        assert_eq!(
            pick_template(&seqs, &TemplateParams::default()),
            Some("CC".to_string())
        );
    }

    #[test]
    fn unicode_length_uses_codepoints() {
        // Same codepoint length; lexicographic byte/codepoint order picks "AA".
        let seqs = strings(&["éé", "AA"]);
        assert_eq!(
            pick_template(&seqs, &params(0.0, 0)),
            Some("AA".to_string())
        );
    }
}

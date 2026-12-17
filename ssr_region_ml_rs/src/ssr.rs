//! Adapter around the hp_tr_finder library (S2).

use anyhow::{bail, Context, Result};
use hp_tr_finder::api::{FinderSpec, KmerFinder, TrFinder};

use crate::model::SsrHit;

pub const UNIT_AND_REPEATS: &str = "2-3,3-3,4-3,5-3,6-3";

/// Parses an hp_tr_finder pattern of the form `(MOTIF)N`.
fn parse_pattern(pattern: &str) -> Result<(String, usize)> {
    let rest = pattern
        .strip_prefix('(')
        .with_context(|| format!("malformed SSR pattern '{pattern}': missing '('"))?;
    let close = rest
        .find(')')
        .with_context(|| format!("malformed SSR pattern '{pattern}': missing ')'"))?;
    let motif = &rest[..close];
    if motif.is_empty() {
        bail!("malformed SSR pattern '{pattern}': empty motif");
    }
    let reps_str = &rest[close + 1..];
    if reps_str.is_empty() || !reps_str.bytes().all(|b| b.is_ascii_digit()) {
        bail!("malformed SSR pattern '{pattern}': missing or invalid repeat count");
    }
    let reps: usize = reps_str
        .parse()
        .with_context(|| format!("malformed SSR pattern '{pattern}': invalid repeat count"))?;
    Ok((motif.to_string(), reps))
}

pub fn new_finder() -> Result<KmerFinder> {
    let spec = FinderSpec::from_unit_spec(UNIT_AND_REPEATS)?.dedup_nested(true);
    Ok(KmerFinder::new(spec)?)
}

/// Find SSR hits on one sequence using an existing finder instance.
pub fn find_ssr_hits_with(finder: &KmerFinder, template: &str) -> Result<Vec<SsrHit>> {
    let regions = finder.find_seq(template);
    let mut hits = Vec::with_capacity(regions.len());
    for (&(start, end), pattern) in regions.iter() {
        let (motif, reps) = parse_pattern(pattern.as_str())?;
        let unit = motif.chars().count();
        if unit == 0 {
            bail!("malformed SSR pattern '{pattern}': empty motif");
        }
        if end < start || end - start != unit * reps {
            bail!(
                "inconsistent SSR pattern '{pattern}' for region {start}..{end}: \
                 motif length {unit} x {reps} repeats != region length"
            );
        }
        hits.push(SsrHit {
            start,
            end,
            motif,
            unit,
            reps,
        });
    }
    hits.sort_by(|a, b| (a.start, a.end, &a.motif).cmp(&(b.start, b.end, &b.motif)));
    Ok(hits)
}

pub fn find_ssr_hits(template: &str) -> Result<Vec<SsrHit>> {
    let finder = new_finder()?;
    find_ssr_hits_with(&finder, template)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    #[test]
    fn fixture_cases_match_exactly() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/ssr_cases.json");
        let text = std::fs::read_to_string(path).unwrap();
        let cases: Vec<Value> = serde_json::from_str(&text).unwrap();
        assert!(!cases.is_empty());
        for case in cases {
            let name = case["name"].as_str().unwrap();
            let template = case["template"].as_str().unwrap();
            let mut expected: Vec<SsrHit> = case["hits"]
                .as_array()
                .unwrap()
                .iter()
                .map(|h| SsrHit {
                    start: h["start"].as_u64().unwrap() as usize,
                    end: h["end"].as_u64().unwrap() as usize,
                    motif: h["motif"].as_str().unwrap().to_string(),
                    unit: h["unit"].as_u64().unwrap() as usize,
                    reps: h["reps"].as_u64().unwrap() as usize,
                })
                .collect();
            expected.sort_by(|a, b| (a.start, a.end, &a.motif).cmp(&(b.start, b.end, &b.motif)));
            let got = find_ssr_hits(template).unwrap();
            assert_eq!(got, expected, "case {name}");
        }
    }

    #[test]
    fn nested_hits_are_deduplicated_to_outer_repeat() {
        let hits = find_ssr_hits("GAAAGAAAGAAAGAAA").unwrap();
        assert_eq!(
            hits,
            vec![SsrHit {
                start: 0,
                end: 16,
                motif: "GAAA".to_string(),
                unit: 4,
                reps: 4,
            }]
        );
    }

    #[test]
    fn empty_template_yields_no_hits() {
        assert!(find_ssr_hits("").unwrap().is_empty());
        assert!(find_ssr_hits("ACGTACGTACCGTA").unwrap().is_empty());
    }

    #[test]
    fn parse_pattern_handles_valid_and_malformed() {
        assert_eq!(parse_pattern("(GAAA)4").unwrap(), ("GAAA".to_string(), 4));
        assert!(parse_pattern("GAAA4").is_err());
        assert!(parse_pattern("(GAAA)").is_err());
        assert!(parse_pattern("(GAAA)x").is_err());
        assert!(parse_pattern("()4").is_err());
    }
}

// ---------------------------------------------------------------------------
// hp_tr_finder 0.9-compatible k-mer finder (used by prod_v4t_d7 parity).
// 0.12 keeps overlapping same-motif chains; 0.9 dropped later overlapping
// chains (regex non-overlap semantics).  The Python prod_v4t_d7 reference was
// generated with the installed hp_tr_finder CLI 0.9.0, so prod_v4t_d7 uses
// this deterministic equivalent while the default `mode` pipeline keeps the
// existing 0.12 library adapter above.
// ---------------------------------------------------------------------------

const BASE_CHARS: [u8; 4] = *b"ACGT";

fn base_code(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn decode_code(mut code: u32, k: usize) -> String {
    let mut bytes = vec![0u8; k];
    for i in (0..k).rev() {
        bytes[i] = BASE_CHARS[(code & 3) as usize];
        code >>= 2;
    }
    String::from_utf8(bytes).expect("base-4 code decodes to ASCII")
}

fn is_primitive_motif(motif: &str) -> bool {
    let bytes = motif.as_bytes();
    let n = bytes.len();
    (1..n).all(|d| {
        if !n.is_multiple_of(d) {
            return true;
        }
        (d..n).any(|i| bytes[i] != bytes[i % d])
    })
}

fn chain_hits_v09(positions: &[u32], k: usize, min_repeats: usize) -> Vec<(usize, usize)> {
    let mut hits = Vec::new();
    let mut run_start = 0usize;
    for i in 1..=positions.len() {
        let broken = i == positions.len() || positions[i] - positions[i - 1] != k as u32;
        if broken {
            if i - run_start >= min_repeats {
                let start = positions[run_start] as usize - k;
                let end = positions[i - 1] as usize;
                if hits.last().is_none_or(|&(_, last_end)| start >= last_end) {
                    hits.push((start, end));
                }
            }
            run_start = i;
        }
    }
    hits
}

#[derive(Clone, Debug)]
struct V09Hit {
    start: usize,
    end: usize,
    motif: String,
}

fn unit_hits_v09(seq: &str, units: &[(u8, u8)]) -> Vec<V09Hit> {
    let bytes = seq.as_bytes();
    let n = bytes.len();
    let mut hits = Vec::new();
    for &(k, min_repeats) in units {
        let kb = k as usize;
        if kb == 0 || kb > 6 || n < kb {
            continue;
        }
        let mask = (1u32 << (2 * kb)) - 1;
        let mut buckets: Vec<Vec<u32>> = vec![Vec::new(); 1usize << (2 * kb)];
        let mut code = 0u32;
        let mut valid_run = 0u32;
        for (i, &b) in bytes.iter().enumerate() {
            match base_code(b) {
                Some(c) => {
                    code = ((code << 2) | c) & mask;
                    valid_run += 1;
                }
                None => valid_run = 0,
            }
            if i + 1 >= kb && valid_run >= kb as u32 {
                buckets[code as usize].push((i + 1) as u32);
            }
        }
        for (code, positions) in buckets.into_iter().enumerate() {
            if positions.len() < min_repeats as usize {
                continue;
            }
            let motif = decode_code(code as u32, kb);
            if !is_primitive_motif(&motif) {
                continue;
            }
            for (s, e) in chain_hits_v09(&positions, kb, min_repeats as usize) {
                hits.push(V09Hit {
                    start: s,
                    end: e,
                    motif: motif.clone(),
                });
            }
        }
    }
    hits
}

fn dedup_rotation_v09(hits: Vec<V09Hit>) -> Vec<V09Hit> {
    let mut ordered: Vec<(usize, usize, usize, String)> = hits
        .into_iter()
        .map(|h| (h.start, h.end, h.motif.len(), h.motif))
        .collect();
    ordered.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.cmp(&a.1)));
    let mut kept_starts: std::collections::HashMap<usize, Vec<usize>> =
        std::collections::HashMap::new();
    let mut out = Vec::new();
    for (start, end, period, motif) in ordered {
        let starts = kept_starts.entry(period).or_default();
        if let Some(&last) = starts.last() {
            if start - last < period {
                continue;
            }
        }
        starts.push(start);
        out.push(V09Hit { start, end, motif });
    }
    out
}

fn dedup_nested_v09(hits: Vec<V09Hit>) -> Vec<V09Hit> {
    let n = hits.len();
    let mut dropped = vec![false; n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            let j_contains_i = hits[j].start <= hits[i].start && hits[i].end <= hits[j].end;
            if !j_contains_i {
                continue;
            }
            let pi = hits[i].motif.len().max(1);
            let pj = hits[j].motif.len().max(1);
            let ci = (hits[i].end - hits[i].start) / pi;
            let cj = (hits[j].end - hits[j].start) / pj;
            if ci <= cj {
                dropped[i] = true;
            } else {
                dropped[j] = true;
            }
        }
    }
    hits.into_iter()
        .enumerate()
        .filter(|(i, _)| !dropped[*i])
        .map(|(_, h)| h)
        .collect()
}

/// hp_tr_finder 0.9-equivalent unit hit finder for `2-3,3-3,4-3,5-3,6-3`
/// with rotation + nested dedup and 0-based half-open coordinates.
pub fn find_ssr_hits_v09(template: &str) -> Result<Vec<SsrHit>> {
    let units: [(u8, u8); 5] = [(2, 3), (3, 3), (4, 3), (5, 3), (6, 3)];
    let raw = unit_hits_v09(template, &units);
    let rot = dedup_rotation_v09(raw);
    let nested = dedup_nested_v09(rot);
    let mut hits: Vec<SsrHit> = nested
        .into_iter()
        .map(|h| {
            let unit = h.motif.chars().count();
            let reps = if unit > 0 {
                (h.end - h.start) / unit
            } else {
                0
            };
            SsrHit {
                start: h.start,
                end: h.end,
                motif: h.motif,
                unit,
                reps,
            }
        })
        .collect();
    hits.sort_by(|a, b| (a.start, a.end, &a.motif).cmp(&(b.start, b.end, &b.motif)));
    Ok(hits)
}

use std::collections::BTreeMap;
use std::io::BufRead;

/// Sequencing error model for pure SSR loci.
///
/// Models P(observed copyNumber | true RepeatUnit x CopyNumber). It combines
/// an optional empirical table (aggregated CSV) with a built-in parametric
/// offset model used as fallback.
#[derive(Debug, Clone)]
pub struct SsrErrorModel {
    /// Empirical distributions keyed by (repeat unit, true copy number),
    /// mapping called copy number to probability.
    tables: BTreeMap<(String, usize), BTreeMap<usize, f64>>,
    /// Fallback distribution over offsets k = obs_cn - true_cn.
    default_offsets: BTreeMap<i32, f64>,
}

/// Probability assigned to called copy numbers missing from an empirical
/// distribution (tail mass).
const TAIL_EPSILON: f64 = 1e-9;

/// Max offset covered by the built-in default model.
const DEFAULT_MAX_OFFSET: i32 = 30;

impl Default for SsrErrorModel {
    fn default() -> Self {
        Self {
            tables: BTreeMap::new(),
            default_offsets: build_default_offsets(),
        }
    }
}

impl SsrErrorModel {
    pub fn p_obs(&self, unit: &[u8], true_cn: usize, obs_cn: i64) -> f64 {
        let obs_cn = obs_cn.max(0) as usize;
        let key = (String::from_utf8_lossy(unit).into_owned(), true_cn);
        match self.tables.get(&key) {
            Some(dist) => dist.get(&obs_cn).copied().unwrap_or(TAIL_EPSILON),
            None => self.default_p_obs(true_cn, obs_cn),
        }
    }

    fn default_p_obs(&self, true_cn: usize, obs_cn: usize) -> f64 {
        let offset = obs_cn as i64 - true_cn as i64;
        let offset = i32::try_from(offset).unwrap_or(DEFAULT_MAX_OFFSET);
        let offset = offset.clamp(-DEFAULT_MAX_OFFSET, DEFAULT_MAX_OFFSET);
        self.default_offsets.get(&offset).copied().unwrap_or(TAIL_EPSILON)
    }

    /// Loads an empirical error model from an aggregated CSV file
    /// (TSV, tab-separated) with header:
    /// `motif, ref, true_base, true_cnt, called, tag, num,
    ///  ratio_within_motif_tag, ratio_within_motif, ratio`.
    ///
    /// Only rows with `tag == "pure"` are loaded. The key is
    /// (true_base, true_cnt); values are normalized called copy number
    /// probabilities taken from `ratio_within_motif_tag` (falling back to
    /// renormalized `num` counts when the ratio column is unusable).
    pub fn from_csv<R: BufRead>(reader: R) -> Result<Self, String> {
        let mut tables: BTreeMap<(String, usize), Vec<(usize, f64, Option<u64>)>> =
            BTreeMap::new();

        for (line_no, line) in reader.lines().enumerate() {
            let line = line.map_err(|e| format!("Error reading error model file: {}", e))?;
            let line = line.trim_end_matches(['\r', '\n']);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.first().copied() == Some("motif") {
                continue; // header row (tolerates comment lines before it)
            }
            if fields.len() < 7 {
                return Err(format!(
                    "Error model file line {}: expected at least 7 tab-separated fields, found {}",
                    line_no + 1,
                    fields.len()
                ));
            }

            let tag = fields[5].trim();
            if tag != "pure" {
                continue;
            }

            let unit = fields[2].trim().to_string();
            let true_cnt = parse_field_usize(&fields[3], "true_cnt", line_no)?;
            let called = parse_field_usize(&fields[4], "called", line_no)?;
            let num = parse_field_u64(&fields[6], "num", line_no)?;

            let ratio = fields
                .get(7)
                .and_then(|v| v.trim().parse::<f64>().ok())
                .filter(|v| (0.0..=1.0).contains(v));

            tables
                .entry((unit, true_cnt))
                .or_default()
                .push((called, ratio.unwrap_or(0.0), Some(num)));
        }

        if tables.is_empty() {
            return Err("Error model file contains no rows with tag 'pure'".to_string());
        }

        let mut normalized = BTreeMap::new();
        for (key, entries) in tables {
            let dist = normalize_entries(&entries, &key)?;
            normalized.insert(key, dist);
        }

        Ok(Self {
            tables: normalized,
            default_offsets: build_default_offsets(),
        })
    }
}

fn parse_field_usize(field: &str, name: &str, line_no: usize) -> Result<usize, String> {
    field.trim().parse::<usize>().map_err(|_| {
        format!(
            "Error model file line {}: invalid {} value '{}'",
            line_no + 1,
            name,
            field.trim()
        )
    })
}

fn parse_field_u64(field: &str, name: &str, line_no: usize) -> Result<u64, String> {
    field.trim().parse::<u64>().map_err(|_| {
        format!(
            "Error model file line {}: invalid {} value '{}'",
            line_no + 1,
            name,
            field.trim()
        )
    })
}

/// Normalizes one (unit, true_cn) distribution. Entries carry either a
/// precomputed ratio or a raw count; ratios are preferred, counts are used
/// to renormalize when ratios are missing/invalid.
fn normalize_entries(
    entries: &[(usize, f64, Option<u64>)],
    key: &(String, usize),
) -> Result<BTreeMap<usize, f64>, String> {
    let key_desc = format!("({}, {})", key.0, key.1);

    // Prefer precomputed ratios when they are available and positive;
    // otherwise fall back to raw counts.
    let ratios_ok = entries.iter().all(|(_, ratio, _)| *ratio > 0.0);

    let (called_values, weights): (Vec<usize>, Vec<f64>) = if ratios_ok {
        (
            entries.iter().map(|(c, _, _)| *c).collect(),
            entries.iter().map(|(_, r, _)| *r).collect(),
        )
    } else {
        (
            entries.iter().map(|(c, _, _)| *c).collect(),
            entries
                .iter()
                .map(|(_, _, num)| num.unwrap_or(0) as f64)
                .collect(),
        )
    };

    let total: f64 = weights.iter().sum();
    if !total.is_finite() || total <= 0.0 {
        return Err(format!(
            "Error model distribution for {} has no positive weight",
            key_desc
        ));
    }

    // Keep precomputed ratios as-is when they already form a proper
    // distribution; renormalize otherwise.
    let already_normalized = (total - 1.0).abs() <= 1e-6;

    let mut dist = BTreeMap::new();
    for (called, weight) in called_values.iter().zip(weights.iter()) {
        let p = if already_normalized {
            *weight
        } else {
            weight / total
        };
        if !(0.0..=1.0).contains(&p) {
            return Err(format!(
                "Error model distribution for {} has invalid probability {}",
                key_desc, p
            ));
        }
        *dist.entry(*called).or_insert(0.0) += p;
    }

    let sum: f64 = dist.values().sum();
    if (sum - 1.0).abs() > 1e-3 {
        return Err(format!(
            "Error model distribution for {} sums to {} (expected ~1.0)",
            key_desc, sum
        ));
    }

    Ok(dist)
}

/// Built-in default model: P(k=0) = 0.9, remaining mass decays geometrically
/// with |k| and is split symmetrically between insertions and deletions.
fn build_default_offsets() -> BTreeMap<i32, f64> {
    let peak: f64 = 0.9;
    let tail: f64 = 1.0 - peak;
    let decay: f64 = 0.1;
    // Sum of decay^|k| for k = 1..=MAX_OFFSET, times 2 (symmetric).
    let raw_tail: f64 = (1..=DEFAULT_MAX_OFFSET)
        .map(|k| decay.powi(k))
        .sum::<f64>()
        * 2.0;

    let mut offsets = BTreeMap::new();
    offsets.insert(0, peak);
    for k in 1..=DEFAULT_MAX_OFFSET {
        let p = tail * decay.powi(k) / raw_tail;
        offsets.insert(k, p);
        offsets.insert(-k, p);
    }
    offsets
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn sum_defaults(model: &SsrErrorModel) -> f64 {
        model.default_offsets.values().sum()
    }

    #[test]
    fn default_model_is_normalized_and_symmetric() {
        let model = SsrErrorModel::default();
        let total = sum_defaults(&model);
        assert!((total - 1.0).abs() < 1e-9, "default model sums to {}", total);

        for k in 1..=DEFAULT_MAX_OFFSET {
            let plus = model.default_offsets.get(&k).copied().unwrap();
            let minus = model.default_offsets.get(&-k).copied().unwrap();
            assert!((plus - minus).abs() < 1e-12);
            assert!(plus < model.default_offsets[&(k - 1).max(0)]);
        }
    }

    #[test]
    fn default_model_lookup() {
        let model = SsrErrorModel::default();
        let p0 = model.p_obs(b"AC", 10, 10);
        let p1 = model.p_obs(b"AC", 10, 11);
        assert!(p0 > 0.8);
        assert!(p1 > 0.0 && p1 < 0.06);
        // Negative observation clamps to zero offset... meaning true_cn == 0.
        assert_eq!(model.p_obs(b"AC", 0, -5), model.p_obs(b"AC", 0, 0));
    }

    const SAMPLE: &str = "\
motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\tratio_within_motif_tag\tratio_within_motif\tratio
(A)3\t3\tA\t3\t1\tpure\t3479\t0.0002723385094871887\t0.0002702613261557808\t1.0
(A)3\t3\tA\t3\t2\tpure\t59204\t0.004634529783178937\t0.004599181245681761\t0.9997276614905128
(A)3\t3\tA\t3\t3\tpure\t12697310\t0.9939541477139339\t0.9863730495001602\t0.9950931317073338
(A)3\t3\tA\t3\t4\tpure\t13748\t0.0010762028825610434\t0.001067994455875158\t0.0011389839933999557
(A)3\t3\tA\t3\t5\tpure\t594\t0.00004649872797797933\t0.00004614407235887721\t0.00006278111083890536
(A)3\t3\tA\t3\t6\tpure\t143\t0.000011194138216920949\t0.000011108758160470439\t0.000016282382860888234
(A)3\t3\tA\t3\t7\tpure\t31\t0.0000024267012917800662\t0.0000024081923284935917\t0.000005088244643958184
(A)3\t3\tA\t3\t8\tpure\t34\t0.0000026615433522749113\t0.0000026412431989929717\t0.0000026615433521559595
(A)3\t3\tA\t3\t0\tmixed\t29\t0.00029536681502907833\t2.2528250814940054e-6\t1.0
(AC)5\t5\tAC\t5\t5\tpure\t990\t0.95\t0.9\t0.9
(AC)5\t5\tAC\t5\t6\tpure\t10\t0.05\t0.05\t0.05
";

    #[test]
    fn csv_loads_pure_rows_only() {
        let model = SsrErrorModel::from_csv(Cursor::new(SAMPLE)).unwrap();
        let key = ("A".to_string(), 3usize);
        let dist = model.tables.get(&key).expect("A/3 table missing");
        assert!(!dist.contains_key(&0), "mixed row must be excluded");
        assert!((dist[&3] - 0.9939541477139339).abs() < 1e-9);
        assert!((dist[&4] - 0.0010762028825610434).abs() < 1e-9);
        let sum: f64 = dist.values().sum();
        assert!((sum - 1.0).abs() < 1e-3, "A/3 sums to {}", sum);
    }

    #[test]
    fn csv_lookup_uses_table_then_epsilon_tail() {
        let model = SsrErrorModel::from_csv(Cursor::new(SAMPLE)).unwrap();
        let p = model.p_obs(b"A", 3, 3);
        assert!((p - 0.9939541477139339).abs() < 1e-9);
        // Called value outside the table gets tail epsilon, not the default model.
        assert_eq!(model.p_obs(b"A", 3, 20), TAIL_EPSILON);
        // Negative observation clamps to zero.
        assert_eq!(model.p_obs(b"A", 3, -1), model.p_obs(b"A", 3, 0));
    }

    #[test]
    fn missing_combination_falls_back_to_default() {
        let model = SsrErrorModel::from_csv(Cursor::new(SAMPLE)).unwrap();
        let default = SsrErrorModel::default();
        assert_eq!(
            model.p_obs(b"TTT", 8, 9),
            default.p_obs(b"TTT", 8, 9),
            "unknown (unit, true_cn) must use the built-in default model"
        );
    }

    #[test]
    fn csv_renormalizes_with_counts_when_ratio_missing() {
        let sample = "\
motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\tratio_within_motif_tag\tratio_within_motif\tratio
(AC)5\t5\tAC\t5\t5\tpure\t90\t\t\t
(AC)5\t5\tAC\t5\t6\tpure\t10\t\t\t
";
        let model = SsrErrorModel::from_csv(Cursor::new(sample)).unwrap();
        assert!((model.p_obs(b"AC", 5, 5) - 0.9).abs() < 1e-9);
        assert!((model.p_obs(b"AC", 5, 6) - 0.1).abs() < 1e-9);
    }

    #[test]
    fn csv_rejects_empty_input() {
        assert!(SsrErrorModel::from_csv(Cursor::new("")).is_err());
        let header_only = "motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\n";
        assert!(SsrErrorModel::from_csv(Cursor::new(header_only)).is_err());
    }

    #[test]
    fn csv_rejects_malformed_numbers() {
        let sample = "\
motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\tratio_within_motif_tag\tratio_within_motif\tratio
(A)3\t3\tA\t3\t3\tpure\tbad\t1.0\t1.0\t1.0
";
        assert!(SsrErrorModel::from_csv(Cursor::new(sample)).is_err());
    }

    #[test]
    fn csv_skips_comments_and_blank_lines() {
        let sample = "# comment\n\n\
motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\tratio_within_motif_tag\tratio_within_motif\tratio\n\
(A)3\t3\tA\t3\t3\tpure\t100\t1.0\t1.0\t1.0\n";
        let model = SsrErrorModel::from_csv(Cursor::new(sample)).unwrap();
        assert!((model.p_obs(b"A", 3, 3) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn csv_header_after_comment_lines_is_detected() {
        let sample = "# generated by pipeline\n# second comment\n\
motif\tref\ttrue_base\ttrue_cnt\tcalled\ttag\tnum\tratio_within_motif_tag\tratio_within_motif\tratio\n\
(A)3\t3\tA\t3\t3\tpure\t100\t1.0\t1.0\t1.0\n";
        let model = SsrErrorModel::from_csv(Cursor::new(sample)).unwrap();
        assert!((model.p_obs(b"A", 3, 3) - 1.0).abs() < 1e-9);
    }
}

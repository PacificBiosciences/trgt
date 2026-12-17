//! Adapter around the amplicut library (S2).

use std::path::{Path, PathBuf};

use amplicut::{load_primers, Config, ProgressMode};
use anyhow::{bail, Result};

use crate::model::BarcodeFastq;

pub struct AmplicutRun {
    pub dir: PathBuf,
    /// Canonical primer names as parsed by amplicut (wide tables drop a
    /// trailing `F`/`f` from the forward name).
    pub primers: Vec<String>,
}

/// Maximum primer name length in characters accepted by amplicut's file
/// naming (`naming::sanitize_component`).
const MAX_PRIMER_NAME_LEN: usize = 120;

/// Returns true for Windows reserved device names (CON, PRN, AUX, NUL,
/// COM1-9, LPT1-9), checking the part before the first `.`.
fn is_windows_reserved(name: &str) -> bool {
    let upper = name.to_ascii_uppercase();
    let stem = upper.split('.').next().unwrap_or("");
    if matches!(stem, "CON" | "PRN" | "AUX" | "NUL") {
        return true;
    }
    let bytes = stem.as_bytes();
    bytes.len() == 4
        && (bytes.starts_with(b"COM") || bytes.starts_with(b"LPT"))
        && (b'1'..=b'9').contains(&bytes[3])
}

/// Validates canonical primer names so amplicut's output file naming is
/// unchanged and safe (no silent sanitization or path collisions).
fn validate_primer_names(names: &[String]) -> Result<()> {
    let mut seen: std::collections::HashMap<String, String> = std::collections::HashMap::new();
    for name in names {
        if name.is_empty() {
            bail!("invalid primer name '': primer name must not be empty");
        }
        if name.chars().count() > MAX_PRIMER_NAME_LEN {
            bail!(
                "invalid primer name '{name}': primer name must be at most \
                 {MAX_PRIMER_NAME_LEN} characters"
            );
        }
        if let Some(bad) = name
            .chars()
            .find(|c| !(c.is_alphanumeric() || matches!(c, '.' | '_' | '-')))
        {
            bail!(
                "invalid primer name '{name}': unsafe character '{bad}'; only alphanumeric \
                 characters, '.', '_' and '-' are allowed"
            );
        }
        if name.starts_with('.') || name.ends_with('.') {
            bail!("invalid primer name '{name}': primer name must not start or end with '.'");
        }
        if is_windows_reserved(name) {
            bail!("invalid primer name '{name}': Windows reserved device name");
        }
        if name.eq_ignore_ascii_case("unmatched") {
            bail!("invalid primer name '{name}': 'unmatched' is reserved by amplicut");
        }
        let key = name.to_lowercase();
        if let Some(previous) = seen.insert(key, name.clone()) {
            bail!(
                "invalid primer name '{name}': duplicates primer name '{previous}' \
                 (case-insensitive)"
            );
        }
    }
    Ok(())
}

pub fn run_amplicut(
    primer_file: &Path,
    barcodes: &[BarcodeFastq],
    out_dir: &Path,
) -> Result<AmplicutRun> {
    let primers = load_primers(primer_file)?;
    let primer_names: Vec<String> = primers.into_iter().map(|p| p.name).collect();
    validate_primer_names(&primer_names)?;

    let amp_dir = out_dir.join("amplicut");
    let config = Config {
        inputs: barcodes.iter().map(|b| b.path.clone()).collect(),
        primer_file: primer_file.to_path_buf(),
        out_dir: amp_dir.clone(),
        normalize_orientation: true,
        trim_primer: false,
        max_edits: 2,
        min_read_q: 20.0,
        min_inner_len: 15,
        min_span: 50,
        max_span: 800,
        seed_len: 12,
        workers: 8,
        batch_size: 20_000,
        recursive: false,
        merge_by_primer: false,
        split_multi: true,
        keep_unmatched: false,
        max_reads: None,
        force: false,
        progress: ProgressMode::Never,
    };
    amplicut::pipeline::run(&config)?;

    Ok(AmplicutRun {
        dir: amp_dir,
        primers: primer_names,
    })
}

pub fn locus_fastq(amp_dir: &Path, barcode: &str, primer: &str) -> PathBuf {
    amp_dir.join(format!("{barcode}__{primer}.fastq"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use tempfile::TempDir;

    const FORWARD: &str = "ACGTACGTACGTACGTACGT";
    const REVERSE: &str = "TTGCAAGCTTGCAAGCTTGC";
    const INSERT: &str = "GATTACAGATTACAGATTACA";

    fn reverse_complement(seq: &str) -> String {
        seq.chars()
            .rev()
            .map(|base| match base {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                other => other,
            })
            .collect()
    }

    fn forward_read() -> String {
        format!("TTTT{FORWARD}{INSERT}{}AAAA", reverse_complement(REVERSE))
    }

    fn fastq(records: &[(&str, &str)]) -> String {
        let mut s = String::new();
        for (name, seq) in records {
            s.push_str(&format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
        s
    }

    fn read_seqs(path: &Path) -> Vec<String> {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(1)
            .step_by(4)
            .map(str::to_string)
            .collect()
    }

    fn write_barcodes(dir: &Path, seqs: &[(&str, &str)]) -> Vec<BarcodeFastq> {
        let path = dir.join("bc1.fastq");
        fs::write(&path, fastq(seqs)).unwrap();
        vec![BarcodeFastq {
            barcode: "bc1".to_string(),
            path,
        }]
    }

    #[test]
    fn primer_name_validation_rules() {
        assert!(validate_primer_names(&[]).is_ok());
        assert!(validate_primer_names(&["P1".into(), "棉花_PC01".into()]).is_ok());
        assert!(validate_primer_names(&[".".into()]).is_err());
        assert!(validate_primer_names(&[".P1".into()]).is_err());
        assert!(validate_primer_names(&["P1.".into()]).is_err());
        assert!(validate_primer_names(&["P 1".into()]).is_err());
        assert!(validate_primer_names(&["P/1".into()]).is_err());
        assert!(validate_primer_names(&["a".repeat(121)]).is_err());
        assert!(validate_primer_names(&["a".repeat(120)]).is_ok());
        assert!(validate_primer_names(&["com1".into()]).is_err());
        assert!(validate_primer_names(&["CON.txt".into()]).is_err());
        assert!(validate_primer_names(&["unmatched".into()]).is_err());
        assert!(validate_primer_names(&["Unmatched".into()]).is_err());
        assert!(validate_primer_names(&["P1".into(), "p1".into()]).is_err());
        assert!(validate_primer_names(&["".into()]).is_err());
    }

    #[test]
    fn locus_fastq_builds_expected_path() {
        let p = locus_fastq(Path::new("/tmp/amp"), "bc1", "P1");
        assert_eq!(p, PathBuf::from("/tmp/amp/bc1__P1.fastq"));
    }

    #[test]
    fn runs_real_amplicut_and_writes_target_fastq() {
        let tmp = TempDir::new().unwrap();
        let primer_file = tmp.path().join("primers.tsv");
        fs::write(&primer_file, format!("P1\t{FORWARD}\t{REVERSE}\n")).unwrap();
        let read = forward_read();
        let barcodes = write_barcodes(tmp.path(), &[("r1", &read)]);
        let out_dir = tmp.path().join("out");

        let run = run_amplicut(&primer_file, &barcodes, &out_dir).unwrap();
        assert_eq!(run.dir, out_dir.join("amplicut"));
        assert_eq!(run.primers, vec!["P1".to_string()]);
        let target = locus_fastq(&run.dir, "bc1", "P1");
        assert!(target.is_file(), "missing {}", target.display());
        let seqs = read_seqs(&target);
        assert_eq!(seqs.len(), 1);
        assert!(seqs[0].contains(INSERT));
        // trim_primer=false keeps the primers in the output read.
        assert!(seqs[0].contains(FORWARD));
    }

    #[test]
    fn wide_table_primer_uses_stripped_canonical_name() {
        let tmp = TempDir::new().unwrap();
        let primer_file = tmp.path().join("primers.csv");
        fs::write(
            &primer_file,
            format!("PrimerName,Forward, ,PrimerName,Reverse\nP1F,{FORWARD},,P1R,{REVERSE}\n"),
        )
        .unwrap();
        let read = forward_read();
        let barcodes = write_barcodes(tmp.path(), &[("r1", &read)]);
        let out_dir = tmp.path().join("out");

        let run = run_amplicut(&primer_file, &barcodes, &out_dir).unwrap();
        assert_eq!(run.primers, vec!["P1".to_string()]);
        assert!(out_dir.join("amplicut/bc1__P1.fastq").is_file());
    }

    #[test]
    fn max_edits_two_allows_two_substitutions_and_rejects_three() {
        // Non-periodic primers: a periodic `ACGT` repeat would let a 2-base
        // 5' mismatch alias to a single deletion and be accepted.
        const FWD: &str = "ACGTTGCAAGTCCTAGGATC";
        const REV: &str = "TGCAGGATCCGTTAGCAGTC";
        let tmp = TempDir::new().unwrap();
        let primer_file = tmp.path().join("primers.tsv");
        fs::write(&primer_file, format!("P1\t{FWD}\t{REV}\n")).unwrap();

        fn mutate(seq: &str, offsets: &[usize]) -> String {
            seq.chars()
                .enumerate()
                .map(|(i, c)| {
                    if offsets.contains(&i) {
                        match c {
                            'A' => 'C',
                            'C' => 'G',
                            'G' => 'T',
                            _ => 'A',
                        }
                    } else {
                        c
                    }
                })
                .collect()
        }

        // One and two substitutions inside the forward primer: accepted with
        // max_edits=2.
        let one_sub = mutate(FWD, &[8]);
        let read_one = format!("TTTT{one_sub}{INSERT}{}AAAA", reverse_complement(REV));
        let two_sub = mutate(FWD, &[8, 9]);
        let read_two = format!("TTTT{two_sub}{INSERT}{}AAAA", reverse_complement(REV));

        // Three substitutions exceed max_edits=2: rejected.
        let three_sub = mutate(FWD, &[8, 9, 10]);
        let read_three = format!("TTTT{three_sub}{INSERT}{}AAAA", reverse_complement(REV));

        let barcodes = write_barcodes(
            tmp.path(),
            &[
                ("one", &read_one),
                ("two", &read_two),
                ("three", &read_three),
            ],
        );
        let out_dir = tmp.path().join("out");
        let run = run_amplicut(&primer_file, &barcodes, &out_dir).unwrap();
        let target = locus_fastq(&run.dir, "bc1", "P1");
        let text = fs::read_to_string(&target).unwrap_or_default();
        let seqs: Vec<&str> = text.lines().skip(1).step_by(4).collect();
        assert_eq!(seqs.len(), 2, "only 1- and 2-edit reads should match");
        assert!(seqs.iter().all(|seq| seq.contains(INSERT)));
    }

    #[test]
    fn split_multi_extracts_two_amplicon_copies_from_one_read() {
        let tmp = TempDir::new().unwrap();
        let primer_file = tmp.path().join("primers.tsv");
        fs::write(&primer_file, format!("P1\t{FORWARD}\t{REVERSE}\n")).unwrap();

        let one_copy = format!("{FORWARD}{INSERT}{}", reverse_complement(REVERSE));
        let read = format!("TTTT{one_copy}TTTT{one_copy}AAAA");
        let barcodes = write_barcodes(tmp.path(), &[("r1", &read)]);
        let out_dir = tmp.path().join("out");

        let run = run_amplicut(&primer_file, &barcodes, &out_dir).unwrap();
        let target = locus_fastq(&run.dir, "bc1", "P1");
        let seqs = read_seqs(&target);
        assert_eq!(seqs.len(), 2, "expected two split fragments");
        for seq in &seqs {
            assert!(seq.contains(INSERT));
        }
    }

    #[test]
    fn unsafe_primer_name_is_rejected() {
        let tmp = TempDir::new().unwrap();
        let primer_file = tmp.path().join("primers.tsv");
        fs::write(&primer_file, format!("P/1\t{FORWARD}\t{REVERSE}\n")).unwrap();
        let read = forward_read();
        let barcodes = write_barcodes(tmp.path(), &[("r1", &read)]);
        let out_dir = tmp.path().join("out");

        let err = run_amplicut(&primer_file, &barcodes, &out_dir)
            .err()
            .expect("unsafe primer name should error");
        let msg = err.to_string();
        assert!(msg.contains("P/1"), "error should name primer: {msg}");
        assert!(
            msg.contains("alphanumeric"),
            "error should state rule: {msg}"
        );
    }
}

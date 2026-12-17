//! Input expansion, FASTQ reading and primer name loading (S1).

use std::collections::HashMap;
use std::ffi::OsStr;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};

use crate::model::BarcodeFastq;

/// Maximum barcode length accepted by amplicut's label sanitizer.
const MAX_BARCODE_LEN: usize = 120;

/// Expand CLI input paths into barcode FASTQ entries sorted by barcode.
///
/// Explicit file paths are used as-is. Directories are scanned at their top
/// level only, keeping regular files with the exact `.fastq` extension.
pub fn collect_barcode_fastqs(inputs: &[PathBuf]) -> Result<Vec<BarcodeFastq>> {
    let mut files = Vec::new();
    for input in inputs {
        let meta = fs::metadata(input).with_context(|| {
            format!(
                "input path does not exist or is unreadable: {}",
                input.display()
            )
        })?;
        if meta.is_dir() {
            files.extend(list_dir_fastqs(input)?);
        } else if meta.is_file() {
            files.push(input.clone());
        } else {
            bail!(
                "input path is neither a regular file nor a directory: {}",
                input.display()
            );
        }
    }

    let mut out: Vec<BarcodeFastq> = Vec::new();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for path in files {
        let barcode = barcode_from_path(&path)?;
        let key = barcode.to_ascii_lowercase();
        if let Some(&idx) = seen.get(&key) {
            let prev = &out[idx];
            bail!(
                "duplicate barcode '{}' in {} conflicts with '{}' in {}",
                barcode,
                path.display(),
                prev.barcode,
                prev.path.display()
            );
        }
        seen.insert(key, out.len());
        out.push(BarcodeFastq { barcode, path });
    }
    out.sort_by(|a, b| a.barcode.cmp(&b.barcode));
    Ok(out)
}

/// Top-level regular `.fastq` files in `dir`, sorted by path for determinism.
fn list_dir_fastqs(dir: &Path) -> Result<Vec<PathBuf>> {
    let entries = fs::read_dir(dir)
        .with_context(|| format!("cannot read input directory {}", dir.display()))?;
    let mut files = Vec::new();
    for entry in entries {
        let entry = entry
            .with_context(|| format!("cannot read entry in input directory {}", dir.display()))?;
        let file_type = entry.file_type().with_context(|| {
            format!(
                "cannot inspect entry {} in input directory {}",
                entry.path().display(),
                dir.display()
            )
        })?;
        if !file_type.is_file() {
            continue;
        }
        let path = entry.path();
        if path.extension() == Some(OsStr::new("fastq")) {
            files.push(path);
        }
    }
    files.sort();
    Ok(files)
}

fn barcode_from_path(path: &Path) -> Result<String> {
    let stem = path.file_stem().and_then(OsStr::to_str).ok_or_else(|| {
        anyhow!(
            "cannot derive a UTF-8 file stem (barcode) from {}",
            path.display()
        )
    })?;
    validate_barcode(stem, path)?;
    Ok(stem.to_string())
}

/// Reject barcodes that amplicut sanitization or `unique_names` would alter.
fn validate_barcode(barcode: &str, path: &Path) -> Result<()> {
    if barcode.is_empty() {
        bail!(
            "invalid barcode from {}: file name has an empty stem",
            path.display()
        );
    }
    if barcode.chars().count() > MAX_BARCODE_LEN {
        bail!(
            "invalid barcode '{}' from {}: length {} exceeds {} characters",
            barcode,
            path.display(),
            barcode.chars().count(),
            MAX_BARCODE_LEN
        );
    }
    if !barcode
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
    {
        bail!(
            "invalid barcode '{}' from {}: only ASCII letters, digits, '.', '_' and '-' are allowed",
            barcode,
            path.display()
        );
    }
    if barcode.starts_with('.') || barcode.ends_with('.') {
        bail!(
            "invalid barcode '{}' from {}: must not start or end with '.'",
            barcode,
            path.display()
        );
    }
    if is_windows_reserved(barcode) {
        bail!(
            "invalid barcode '{}' from {}: name is reserved on Windows",
            barcode,
            path.display()
        );
    }
    Ok(())
}

fn is_windows_reserved(barcode: &str) -> bool {
    let stem = barcode.split('.').next().unwrap_or("").to_ascii_uppercase();
    matches!(stem.as_str(), "CON" | "PRN" | "AUX" | "NUL")
        || (stem.len() == 4
            && (stem.starts_with("COM") || stem.starts_with("LPT"))
            && matches!(stem.as_bytes()[3], b'1'..=b'9'))
}

/// Read the sequence line (line index 1 of each 4-line record) from a FASTQ
/// file. A missing file yields an empty vector, mirroring the Python baseline.
pub fn read_fastq_seqs(path: &Path) -> Result<Vec<String>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let text = fs::read_to_string(path)
        .with_context(|| format!("cannot read FASTQ file {}", path.display()))?;
    Ok(text
        .lines()
        .enumerate()
        .filter(|(i, _)| i % 4 == 1)
        .map(|(_, line)| line.trim().to_string())
        .collect())
}

/// Load canonical primer names via amplicut so output file names match.
pub fn load_primer_names(path: &Path) -> Result<Vec<String>> {
    let primers = amplicut::load_primers(path)
        .with_context(|| format!("cannot load primer table {}", path.display()))?;
    Ok(primers.into_iter().map(|primer| primer.name).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use tempfile::TempDir;

    fn touch(dir: &Path, name: &str, content: &str) -> PathBuf {
        let path = dir.join(name);
        fs::write(&path, content).unwrap();
        path
    }

    #[test]
    fn collect_single_explicit_file() {
        let tmp = TempDir::new().unwrap();
        let path = touch(tmp.path(), "barcodeA.fastq", "@r\nACGT\n+\nIIII\n");
        let got = collect_barcode_fastqs(std::slice::from_ref(&path)).unwrap();
        assert_eq!(
            got,
            vec![BarcodeFastq {
                barcode: "barcodeA".to_string(),
                path
            }]
        );
    }

    #[test]
    fn collect_multiple_files_sorted_by_barcode() {
        let tmp = TempDir::new().unwrap();
        let b = touch(tmp.path(), "b.fastq", "");
        let a = touch(tmp.path(), "a.fastq", "");
        let c = touch(tmp.path(), "c.fastq", "");
        let got = collect_barcode_fastqs(&[b.clone(), c, a.clone()]).unwrap();
        let barcodes: Vec<&str> = got.iter().map(|x| x.barcode.as_str()).collect();
        assert_eq!(barcodes, vec!["a", "b", "c"]);
        assert_eq!(got[0].path, a);
        assert_eq!(got[1].path, b);
    }

    #[test]
    fn collect_explicit_non_fastq_extension_accepted() {
        let tmp = TempDir::new().unwrap();
        let path = touch(tmp.path(), "sample.txt", "");
        let got = collect_barcode_fastqs(std::slice::from_ref(&path)).unwrap();
        assert_eq!(got[0].barcode, "sample");
        assert_eq!(got[0].path, path);
    }

    #[test]
    fn collect_directory_top_level_only_regular_fastq() {
        let tmp = TempDir::new().unwrap();
        let f1 = touch(tmp.path(), "one.fastq", "");
        let f2 = touch(tmp.path(), "two.fastq", "");
        touch(tmp.path(), "three.fastq.gz", "");
        touch(tmp.path(), "notes.txt", "");
        touch(tmp.path(), "UPPER.FASTQ", "");
        fs::create_dir(tmp.path().join("subdir")).unwrap();
        touch(&tmp.path().join("subdir"), "nested.fastq", "");
        // Directory entries should also include files with dots in their barcode.
        let f3 = touch(tmp.path(), "v1.sample.fastq", "");

        let got = collect_barcode_fastqs(&[tmp.path().to_path_buf()]).unwrap();
        let pairs: Vec<(String, PathBuf)> = got.into_iter().map(|x| (x.barcode, x.path)).collect();
        assert_eq!(
            pairs,
            vec![
                ("one".to_string(), f1),
                ("two".to_string(), f2),
                ("v1.sample".to_string(), f3),
            ]
        );
    }

    #[test]
    fn collect_mixed_directory_and_explicit_files() {
        let tmp = TempDir::new().unwrap();
        let dir = tmp.path().join("dir");
        fs::create_dir(&dir).unwrap();
        let d = touch(&dir, "b.fastq", "");
        let e = touch(tmp.path(), "a.more", "");
        // Explicit files have no extension filter; barcode is always the stem.
        let got = collect_barcode_fastqs(&[dir, e.clone()]).unwrap();
        let barcodes: Vec<&str> = got.iter().map(|x| x.barcode.as_str()).collect();
        assert_eq!(barcodes, vec!["a", "b"]);
        assert_eq!(got[0].path, e);
        assert_eq!(got[1].path, d);
    }

    #[test]
    fn empty_directory_yields_empty() {
        let tmp = TempDir::new().unwrap();
        let got = collect_barcode_fastqs(&[tmp.path().to_path_buf()]).unwrap();
        assert!(got.is_empty());
    }

    #[test]
    fn missing_input_path_errors() {
        let tmp = TempDir::new().unwrap();
        let missing = tmp.path().join("nope.fastq");
        let err = collect_barcode_fastqs(&[missing]).unwrap_err().to_string();
        assert!(err.contains("nope.fastq"), "unexpected error: {err}");
    }

    #[test]
    fn duplicate_barcode_errors() {
        let tmp = TempDir::new().unwrap();
        let d1 = tmp.path().join("d1");
        let d2 = tmp.path().join("d2");
        fs::create_dir(&d1).unwrap();
        fs::create_dir(&d2).unwrap();
        touch(&d1, "sample.fastq", "");
        touch(&d2, "sample.fastq", "");
        let err = collect_barcode_fastqs(&[d1, d2]).unwrap_err().to_string();
        assert!(err.contains("sample"), "unexpected error: {err}");
    }

    #[test]
    fn case_insensitive_duplicate_barcode_errors() {
        let tmp = TempDir::new().unwrap();
        let d1 = tmp.path().join("d1");
        let d2 = tmp.path().join("d2");
        fs::create_dir(&d1).unwrap();
        fs::create_dir(&d2).unwrap();
        touch(&d1, "Sample.fastq", "");
        touch(&d2, "sample.fastq", "");
        let err = collect_barcode_fastqs(&[d1, d2]).unwrap_err().to_string();
        assert!(
            err.contains("Sample") || err.contains("sample"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn invalid_barcode_stems_error_with_path() {
        let tmp = TempDir::new().unwrap();
        let bad_names = [
            "has space.fastq",
            "bad:name.fastq",
            "棉花.fastq",
            ".hidden.fastq",
            "trailingdot..fastq",
            "CON.fastq",
            "con.txt",
            "Prn.fastq",
            "aux.fastq",
            "nul.fastq",
            "COM1.fastq",
            "lpt9.fastq",
        ];
        for name in bad_names {
            let path = touch(tmp.path(), name, "");
            let err = collect_barcode_fastqs(&[path]).unwrap_err().to_string();
            assert!(
                err.contains(name),
                "error for {name:?} should mention path, got: {err}"
            );
        }
    }

    #[test]
    fn barcode_length_limit_is_120() {
        let tmp = TempDir::new().unwrap();
        let ok_name = format!("{}.fastq", "a".repeat(120));
        let ok_path = touch(tmp.path(), &ok_name, "");
        let got = collect_barcode_fastqs(&[ok_path]).unwrap();
        assert_eq!(got[0].barcode, "a".repeat(120));

        let bad_name = format!("{}.fastq", "a".repeat(121));
        let bad_path = touch(tmp.path(), &bad_name, "");
        assert!(collect_barcode_fastqs(&[bad_path]).is_err());
    }

    #[test]
    fn allowed_barcode_characters_accepted() {
        let tmp = TempDir::new().unwrap();
        let path = touch(tmp.path(), "Sample_01-v2.3.fastq", "");
        let got = collect_barcode_fastqs(&[path]).unwrap();
        assert_eq!(got[0].barcode, "Sample_01-v2.3");
    }

    #[test]
    fn read_fastq_seqs_missing_returns_empty() {
        let tmp = TempDir::new().unwrap();
        let seqs = read_fastq_seqs(&tmp.path().join("absent.fastq")).unwrap();
        assert!(seqs.is_empty());
    }

    #[test]
    fn read_fastq_seqs_basic() {
        let tmp = TempDir::new().unwrap();
        let path = touch(
            tmp.path(),
            "x.fastq",
            "@r1\nACGTACGT\n+\nIIIIIIII\n@r2 desc\n  TTTT  \n+\nIIII\n",
        );
        assert_eq!(
            read_fastq_seqs(&path).unwrap(),
            vec!["ACGTACGT".to_string(), "TTTT".to_string()]
        );
    }

    #[test]
    fn read_fastq_seqs_crlf_and_trailing_lines() {
        let tmp = TempDir::new().unwrap();
        let path = touch(
            tmp.path(),
            "x.fastq",
            "@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nGGGG\r\n+\r\nIIII\r\n\r\n",
        );
        assert_eq!(
            read_fastq_seqs(&path).unwrap(),
            vec!["ACGT".to_string(), "GGGG".to_string()]
        );
    }

    #[test]
    fn read_fastq_seqs_partial_record_takes_every_fifth_line_as_seq() {
        let tmp = TempDir::new().unwrap();
        let path = touch(tmp.path(), "x.fastq", "@r1\nACGT\n+\n");
        assert_eq!(read_fastq_seqs(&path).unwrap(), vec!["ACGT".to_string()]);
    }

    #[test]
    fn read_fastq_seqs_invalid_utf8_errors_with_path() {
        let tmp = TempDir::new().unwrap();
        let path = tmp.path().join("bad.fastq");
        fs::write(&path, b"@r1\nAC\xffGT\n+\nIIII\n").unwrap();
        let err = read_fastq_seqs(&path).unwrap_err().to_string();
        assert!(err.contains("bad.fastq"), "unexpected error: {err}");
    }

    #[test]
    fn load_primer_names_long_canonical_table() {
        let tmp = TempDir::new().unwrap();
        let path = touch(
            tmp.path(),
            "primers.tsv",
            "name\tforward\treverse\nPM01\tACGTACGTACGT\tTTGCAAGCTTGC\nPM02\tGGGGAAAACCCC\tAAAACCCCGGGG\n",
        );
        assert_eq!(
            load_primer_names(&path).unwrap(),
            vec!["PM01".to_string(), "PM02".to_string()]
        );
    }

    #[test]
    fn load_primer_names_long_mapped_table() {
        let tmp = TempDir::new().unwrap();
        let path = touch(
            tmp.path(),
            "primers.tsv",
            concat!(
                "PrimerID\tPrimerName\tChrom\tTm\tF\tR\tExpectLength\n",
                "PG01\tGm016\t9\t60\tAGTTAGGGTGATCAGAAAACTGTAA\tGATTGCTCCAACGTATTAAGCACTT\t327-372\n",
                "PG02\tGm017\t9\t60\tAGTTAGGGTGATCAGAAAACTGTAAC\tGATTGCTCCAACGTATTAAGCACTTC\t300-350\n",
            ),
        );
        assert_eq!(
            load_primer_names(&path).unwrap(),
            vec!["PG01".to_string(), "PG02".to_string()]
        );
    }

    #[test]
    fn load_primer_names_wide_table_strips_trailing_f() {
        let tmp = TempDir::new().unwrap();
        let path = touch(
            tmp.path(),
            "primers.csv",
            concat!(
                "引物名称,正向引物5'-3',,引物名称,反向引物5'-3'\n",
                "PM01F,ACGTACGTACGT,,PM01R,TTGCAAGCTTGC\n",
                "PG02f,GGGGAAAACCCC,,PG02R,AAAACCCCGGGG\n",
            ),
        );
        assert_eq!(
            load_primer_names(&path).unwrap(),
            vec!["PM01".to_string(), "PG02".to_string()]
        );
    }

    #[test]
    fn load_primer_names_missing_file_errors() {
        let tmp = TempDir::new().unwrap();
        assert!(load_primer_names(&tmp.path().join("missing.tsv")).is_err());
    }
}

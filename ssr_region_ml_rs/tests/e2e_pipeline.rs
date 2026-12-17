//! End-to-end tests driving the real amplicut / hp_tr_finder / rsedlib stack.

use std::fs;
use std::path::{Path, PathBuf};

use ssr_region_ml_rs::cli::{Cli, FlankDiscovery};
use ssr_region_ml_rs::pipeline;

const F1: &str = "GCTAGTCATGCCAGTCAGTTAC";
const R1: &str = "CAGTACGTCAGTTGCAATGCC";
const F2: &str = "CCATGTCAGCTAGTCAGTTGCA";
const R2: &str = "GTCAGCCATAGCTTGACCGTA";
const FLANK_L: &str = "GCTTAGCGATCCGTAGTCAGCAAGGTCCTA";
const FLANK_R: &str = "CATGGTCAGCCATAGCTTGACCGTATCAGA";
const SSR_HOM: &str = "ACACACACACACACAC";
const SSR_HET_A: &str = "ATGATGATGATGATGATG";
const SSR_HET_B: &str = "ATGATGATGATGATGATGATGATG";

fn reverse_complement(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|b| match b {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

fn fastq_record(idx: usize, seq: &str) -> String {
    format!("@r{idx}\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
}

fn write_reads(
    f: &mut String,
    primer_f: &str,
    primer_r: &str,
    insert: &str,
    count: usize,
    start: usize,
) {
    let read = format!("{primer_f}{insert}{}", reverse_complement(primer_r));
    for i in 0..count {
        f.push_str(&fastq_record(start + i, &read));
    }
}

fn build_fixture(root: &Path) -> (PathBuf, PathBuf) {
    let primers = root.join("primers.csv");
    let primer_text = format!(
        "引物名称,正向引物5'-3',,引物名称,反向引物5'-3'\n\
         P1F,{F1},,P1R,{R1}\n\
         P2F,{F2},,P2R,{R2}\n"
    );
    fs::write(&primers, primer_text).unwrap();

    let input_dir = root.join("barcodes");
    fs::create_dir_all(input_dir.join("nested")).unwrap();
    fs::write(
        input_dir.join("nested").join("ignored.fastq"),
        b"@x\nA\n+\nI\n",
    )
    .unwrap();
    fs::write(input_dir.join("notes.txt"), b"not fastq").unwrap();
    fs::write(input_dir.join("ignored.fastq.gz"), b"gz").unwrap();

    let insert_hom = format!("{FLANK_L}{SSR_HOM}{FLANK_R}");
    let insert_het_a = format!("{FLANK_L}{SSR_HET_A}{FLANK_R}");
    let insert_het_b = format!("{FLANK_L}{SSR_HET_B}{FLANK_R}");

    let mut bc1 = String::new();
    // bc1 x P1: one homozygous SSR length
    write_reads(&mut bc1, F1, R1, &insert_hom, 30, 0);
    // bc1 x P2: heterozygous SSR lengths (30 reads each)
    write_reads(&mut bc1, F2, R2, &insert_het_a, 30, 100);
    write_reads(&mut bc1, F2, R2, &insert_het_b, 30, 200);
    fs::write(input_dir.join("bc1.fastq"), bc1).unwrap();

    // bc2: reads that match no primer
    let mut bc2 = String::new();
    for i in 0..5 {
        bc2.push_str(&fastq_record(
            i,
            "TTTTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGG",
        ));
    }
    fs::write(input_dir.join("bc2.fastq"), bc2).unwrap();

    (primers, input_dir)
}

fn read_calls(path: &Path) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next().unwrap(),
        "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary"
    );
    lines
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

#[test]
fn directory_input_end_to_end_and_force() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out");

    let cli = Cli {
        primers: primers.clone(),
        out_dir: out_dir.clone(),
        force: false,
        diagnostics: None,
        flank_discovery: FlankDiscovery::Mode,
        repeat_normalize: true,
        inputs: vec![input_dir.clone()],
    };
    pipeline::run(&cli).unwrap();

    let calls_path = out_dir.join("calls.tsv");
    let rows = read_calls(&calls_path);
    assert_eq!(rows.len(), 4, "expected 2 barcodes x 2 primers");
    let keys: Vec<(&str, &str)> = rows
        .iter()
        .map(|r| (r[0].as_str(), r[1].as_str()))
        .collect();
    assert_eq!(
        keys,
        vec![("bc1", "P1"), ("bc1", "P2"), ("bc2", "P1"), ("bc2", "P2")]
    );

    // bc1 x P1: homozygous call from real SSR measurement
    let r = &rows[0];
    assert_eq!(r[3], "hom", "row: {:?}", r);
    assert_ne!(r[2], ".");
    assert_eq!(r[4], "ssr_region");
    assert_eq!(r[5], "30");
    assert!(r[6].parse::<usize>().unwrap() >= 1);
    assert!(r[7].parse::<usize>().unwrap() > 0);
    assert!(r[9].contains(":hom:unit="), "summary: {}", r[9]);

    // bc1 x P2: heterozygous call with two alleles
    let r = &rows[1];
    assert_eq!(r[3], "het", "row: {:?}", r);
    assert!(r[2].contains('/'), "genotype: {}", r[2]);
    assert_eq!(r[5], "60");
    assert!(r[9].contains("het"), "summary: {}", r[9]);

    // bc2 loci have no amplicon reads
    for r in &rows[2..] {
        assert_eq!(r[2], ".");
        assert_eq!(r[3], "no_call");
        assert_eq!(r[5], "0");
        assert_eq!(r[6], "0");
        assert_eq!(r[7], "0");
        assert_eq!(r[9], "NO_SSR(whole):.");
    }

    // amplicut output and flanks.tsv were created (owned output paths)
    assert!(out_dir.join("amplicut").is_dir());
    let flanks_path = out_dir.join("flanks.tsv");
    assert!(flanks_path.exists());
    let flank_text = fs::read_to_string(&flanks_path).unwrap();
    let mut flines = flank_text.lines();
    assert_eq!(
        flines.next().unwrap(),
        "barcode\tprimer\tregion_id\tleft_flank\tright_flank\tsupport\tsupport_frac\tunit\tmotif\tn_reads\tanchor_support_reads\tanchor_frac\trepeat_support_reads\trepeat_frac\tmax_inter_purity\tcluster_support\tcluster_reads\tcluster_frac\tn_instances\tn_reliable_instances\tmode_detected\tref_detected\tis_hard_candidate\tflank_source\tflank_len_l\tflank_len_r\thomology_ok\thomology_l\thomology_r\tlocus_ms\tlocus_me\tlocus_lo\tlocus_hi\tmax_span\trep_span\tspan\tmotif_norms"
    );
    let first_flanks: Vec<Vec<String>> = flines
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    assert!(!first_flanks.is_empty());
    assert!(first_flanks.iter().all(|r| r.len() == 37));
    assert!(first_flanks.iter().any(|r| r[0] == "bc1" && r[1] == "P1"));
    assert!(first_flanks.iter().any(|r| r[0] == "bc1" && r[1] == "P2"));

    // A non-empty output directory is refused without --force.
    fs::write(out_dir.join("keep.txt"), b"keep me").unwrap();
    let err = pipeline::run(&cli).unwrap_err().to_string();
    assert!(err.contains("not empty"), "unexpected error: {err}");

    // With --force only owned outputs are replaced; unrelated files survive.
    let cli_force = Cli { force: true, ..cli };
    pipeline::run(&cli_force).unwrap();
    assert!(out_dir.join("keep.txt").exists());
    let rows2 = read_calls(&calls_path);
    assert_eq!(rows, rows2);
    assert_eq!(
        fs::read_to_string(&flanks_path).unwrap(),
        flank_text,
        "flanks.tsv should be reproduced identically after --force"
    );
}

#[test]
fn prod_v4t_d7_end_to_end_on_synthetic_fixture() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out_prod");
    let cli = Cli {
        primers,
        out_dir: out_dir.clone(),
        force: false,
        diagnostics: None,
        flank_discovery: FlankDiscovery::ProdV4tD7,
        repeat_normalize: true,
        inputs: vec![input_dir],
    };
    pipeline::run(&cli).unwrap();
    let rows = read_calls(&out_dir.join("calls.tsv"));
    assert_eq!(rows.len(), 4);
    assert_eq!(rows[0][3], "hom", "bc1 P1: {:?}", rows[0]);
    assert_eq!(rows[1][3], "het", "bc1 P2: {:?}", rows[1]);
    for r in &rows[2..] {
        assert_eq!(r[2], ".");
        assert_eq!(r[3], "no_call");
        assert_eq!(r[9], "NO_SSR(whole):.");
    }
    let flank_text = fs::read_to_string(out_dir.join("flanks.tsv")).unwrap();
    let mut lines = flank_text.lines();
    assert_eq!(
        lines.next().unwrap(),
        "barcode\tprimer\tregion_id\tleft_flank\tright_flank\tsupport\tsupport_frac\tunit\tmotif\tn_reads\tanchor_support_reads\tanchor_frac\trepeat_support_reads\trepeat_frac\tmax_inter_purity\tcluster_support\tcluster_reads\tcluster_frac\tn_instances\tn_reliable_instances\tmode_detected\tref_detected\tis_hard_candidate\tflank_source\tflank_len_l\tflank_len_r\thomology_ok\thomology_l\thomology_r\tlocus_ms\tlocus_me\tlocus_lo\tlocus_hi\tmax_span\trep_span\tspan\tmotif_norms"
    );
    let flank_rows: Vec<Vec<String>> = lines
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    assert!(!flank_rows.is_empty());
    assert!(flank_rows.iter().all(|r| r.len() == 37));
    assert!(flank_rows.iter().any(|r| r[0] == "bc1" && r[1] == "P1"));
    // prod_v4t_d7 columns must be populated
    let p1 = flank_rows
        .iter()
        .find(|r| r[0] == "bc1" && r[1] == "P1")
        .unwrap();
    assert!(!p1[3].is_empty() && !p1[4].is_empty());
    assert!(!p1[6].is_empty() && !p1[10].is_empty());
}

#[test]
fn explicit_multiple_files_and_duplicate_barcode_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out_explicit");
    let cli = Cli {
        primers: primers.clone(),
        out_dir: out_dir.clone(),
        force: false,
        diagnostics: None,
        flank_discovery: FlankDiscovery::Mode,
        repeat_normalize: true,
        inputs: vec![input_dir.join("bc1.fastq"), input_dir.join("bc2.fastq")],
    };
    pipeline::run(&cli).unwrap();
    let rows = read_calls(&out_dir.join("calls.tsv"));
    assert_eq!(rows.len(), 4);
    assert_eq!(rows[0][0], "bc1");
    assert_eq!(rows[3][0], "bc2");

    // Two explicit files with the same stem must be rejected.
    let dup_dir = tmp.path().join("dup");
    fs::create_dir_all(&dup_dir).unwrap();
    fs::copy(input_dir.join("bc1.fastq"), dup_dir.join("bc1.fastq")).unwrap();
    let other = tmp.path().join("other");
    fs::create_dir_all(&other).unwrap();
    fs::copy(input_dir.join("bc1.fastq"), other.join("bc1.fastq")).unwrap();
    let bad = Cli {
        primers,
        out_dir: tmp.path().join("out_bad"),
        force: false,
        diagnostics: None,
        flank_discovery: FlankDiscovery::Mode,
        repeat_normalize: true,
        inputs: vec![dup_dir.join("bc1.fastq"), other.join("bc1.fastq")],
    };
    let err = pipeline::run(&bad).unwrap_err().to_string();
    assert!(
        err.to_lowercase().contains("duplicate"),
        "unexpected error: {err}"
    );
}

//! Development-time validation driver: run the `prod_v4t_d7` flank discovery,
//! measurement and genotyping code paths over pre-cut per-locus FASTQ files.
//!
//! This bypasses only the amplicut stage so the Rust algorithm can be compared
//! field-for-field against the Python reference on identical input reads.
//! It is used by `scripts/validate_corn_parity.py` and is not part of the
//! production CLI.

use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;

use ssr_region_ml_rs::amplicut_stage::locus_fastq;
use ssr_region_ml_rs::flank::{self, FlankRow};
use ssr_region_ml_rs::genotype::{self, GenotypeOpts};
use ssr_region_ml_rs::inputs;
use ssr_region_ml_rs::kernel::GenericBank;
use ssr_region_ml_rs::model::LocusMeasurement;

struct Args {
    amp_dir: PathBuf,
    primers: PathBuf,
    barcodes: PathBuf,
    out_dir: PathBuf,
}

fn parse_args() -> Result<Args> {
    let mut args = std::env::args().skip(1);
    let mut amp_dir = None;
    let mut primers = None;
    let mut barcodes = None;
    let mut out_dir = None;
    while let Some(flag) = args.next() {
        let mut take = || -> Result<String> {
            args.next()
                .with_context(|| format!("missing value for {flag}"))
        };
        match flag.as_str() {
            "--amp-dir" => amp_dir = Some(PathBuf::from(take()?)),
            "--primers" => primers = Some(PathBuf::from(take()?)),
            "--barcodes" => barcodes = Some(PathBuf::from(take()?)),
            "--out-dir" => out_dir = Some(PathBuf::from(take()?)),
            other => bail!("unknown argument: {other}"),
        }
    }
    Ok(Args {
        amp_dir: amp_dir.context("--amp-dir is required")?,
        primers: primers.context("--primers is required")?,
        barcodes: barcodes.context("--barcodes is required")?,
        out_dir: out_dir.context("--out-dir is required")?,
    })
}

fn main() -> Result<()> {
    let args = parse_args()?;
    if args.out_dir.exists() {
        let mut entries = fs::read_dir(&args.out_dir)
            .with_context(|| format!("cannot read output directory {}", args.out_dir.display()))?;
        if entries.next().is_some() {
            bail!("output directory is not empty: {}", args.out_dir.display());
        }
    } else {
        fs::create_dir_all(&args.out_dir).with_context(|| {
            format!("cannot create output directory {}", args.out_dir.display())
        })?;
    }

    let primers = inputs::load_primer_names(&args.primers)?;
    let barcode_text = fs::read_to_string(&args.barcodes)
        .with_context(|| format!("cannot read barcodes file {}", args.barcodes.display()))?;
    let barcodes: Vec<String> = barcode_text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    if barcodes.is_empty() {
        bail!("no barcodes in {}", args.barcodes.display());
    }

    let mut tasks = Vec::with_capacity(barcodes.len() * primers.len());
    for barcode in &barcodes {
        for primer in &primers {
            tasks.push((
                barcode.clone(),
                primer.clone(),
                locus_fastq(&args.amp_dir, barcode, primer),
            ));
        }
    }

    let results: Vec<(LocusMeasurement, Vec<FlankRow>)> = tasks
        .par_iter()
        .map(
            |(barcode, primer, path)| -> Result<(LocusMeasurement, Vec<FlankRow>)> {
                let ctx = || format!("locus barcode={barcode} primer={primer}");
                let seqs = inputs::read_fastq_seqs(path).with_context(ctx)?;
                flank::discover_prod_v4t_d7(&seqs, barcode, primer).with_context(ctx)
            },
        )
        .collect::<Result<Vec<_>>>()?;

    let mut flanks = Vec::new();
    let mut measurements = Vec::with_capacity(results.len());
    for (measurement, mut rows) in results {
        measurements.push(measurement);
        flanks.append(&mut rows);
    }

    let opts = GenotypeOpts::default();
    let calls = measurements
        .par_iter()
        .map_init(GenericBank::embedded, |bank, rec| {
            genotype::genotype_locus(rec, bank, &opts)
        })
        .collect::<Vec<_>>();
    genotype::write_calls_tsv(&args.out_dir.join("calls.tsv"), &calls, &measurements)?;
    flank::write_flanks_tsv(&args.out_dir.join("flanks.tsv"), &flanks)?;
    Ok(())
}

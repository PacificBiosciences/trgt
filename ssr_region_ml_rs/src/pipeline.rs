//! Orchestration of the end-to-end pipeline.
//!
//! This module wires the stages together and contains no domain algorithms.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rayon::prelude::*;

use crate::amplicut_stage::{self, locus_fastq};
use crate::cli::{Cli, FlankDiscovery};
use crate::flank;
use crate::genotype::{self, GenotypeOpts};
use crate::inputs;
use crate::kernel::GenericBank;
use crate::measure::{self, MeasureParams};
use crate::model::{LocusCall, LocusMeasurement};
use crate::ssr;
use crate::template::{self, TemplateParams};

struct LocusTask {
    barcode: String,
    primer: String,
    path: PathBuf,
}

/// Runs the full pipeline: amplicut -> template -> SSR hits -> measurement ->
/// genotyping -> `<out_dir>/calls.tsv`.
pub fn run(cli: &Cli) -> Result<()> {
    cli.validate()?;

    let barcodes = inputs::collect_barcode_fastqs(&cli.inputs)?;
    if barcodes.is_empty() {
        bail!("no .fastq inputs found");
    }
    let loaded_primers = inputs::load_primer_names(&cli.primers)?;

    prepare_out_dir(cli)?;

    let amp = amplicut_stage::run_amplicut(&cli.primers, &barcodes, &cli.out_dir)
        .context("amplicut stage failed")?;
    if amp.primers != loaded_primers {
        bail!(
            "primer names changed between loading ({:?}) and amplicut ({:?})",
            loaded_primers,
            amp.primers
        );
    }
    let primers = amp.primers;

    let mut tasks = Vec::with_capacity(barcodes.len() * primers.len());
    for bc in &barcodes {
        for primer in &primers {
            tasks.push(LocusTask {
                barcode: bc.barcode.clone(),
                primer: primer.clone(),
                path: locus_fastq(&amp.dir, &bc.barcode, primer),
            });
        }
    }
    log::info!(
        "measuring {} locus(ies) ({} barcode(s) x {} primer(s))",
        tasks.len(),
        barcodes.len(),
        primers.len()
    );

    let template_params = TemplateParams::default();
    let measure_params = MeasureParams {
        repeat_normalize: cli.repeat_normalize,
        ..MeasureParams::default()
    };

    let results: Vec<(LocusMeasurement, Vec<flank::FlankRow>)> = tasks
        .par_iter()
        .map(|task| match cli.flank_discovery {
            FlankDiscovery::Mode => measure_task_mode(task, &template_params, &measure_params),
            FlankDiscovery::ProdV4tD7 => measure_task_prod(task),
        })
        .collect::<Result<Vec<_>>>()?;
    let mut flanks: Vec<flank::FlankRow> = Vec::new();
    let mut measurements: Vec<LocusMeasurement> = Vec::with_capacity(results.len());
    for (m, mut f) in results {
        measurements.push(m);
        flanks.append(&mut f);
    }

    log::info!("calling genotypes");
    let opts = GenotypeOpts::default();
    let calls: Vec<LocusCall> = measurements
        .par_iter()
        .map_init(GenericBank::embedded, |bank, rec| {
            genotype::genotype_locus(rec, bank, &opts)
        })
        .collect();

    let calls_path = cli.out_dir.join("calls.tsv");
    genotype::write_calls_tsv(&calls_path, &calls, &measurements)?;
    log::info!("wrote {} -> {}", calls.len(), calls_path.display());
    let flanks_path = cli.out_dir.join("flanks.tsv");
    flank::write_flanks_tsv(&flanks_path, &flanks)?;
    log::info!(
        "wrote {} flank rows -> {}",
        flanks.len(),
        flanks_path.display()
    );
    if let Some(diag_path) = &cli.diagnostics {
        write_diagnostics(diag_path, &measurements)?;
        log::info!(
            "wrote {} diagnostics -> {}",
            measurements.len(),
            diag_path.display()
        );
    }
    Ok(())
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn write_u64_map<W: Write>(w: &mut W, m: &BTreeMap<usize, u64>) -> std::io::Result<()> {
    write!(w, "{{")?;
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        write!(w, "\"{k}\":{v}")?;
    }
    write!(w, "}}")
}

fn write_i32_map<W: Write>(w: &mut W, m: &BTreeMap<i32, u64>) -> std::io::Result<()> {
    write!(w, "{{")?;
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        write!(w, "\"{k}\":{v}")?;
    }
    write!(w, "}}")
}

fn write_vec_counts<W: Write>(w: &mut W, m: &BTreeMap<Vec<i32>, u64>) -> std::io::Result<()> {
    write!(w, "{{")?;
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        let key = k
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(",");
        write!(w, "\"{key}\":{v}")?;
    }
    write!(w, "}}")
}

fn write_diagnostics(path: &Path, measurements: &[LocusMeasurement]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    let mut sorted: Vec<&LocusMeasurement> = measurements.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str()).cmp(&(b.barcode.as_str(), b.primer.as_str()))
    });
    for m in sorted {
        write!(
            w,
            "{{\"barcode\":\"{}\",\"primer\":\"{}\",\"n_reads\":{},\"template_len\":{},\"raw_len_counts\":",
            json_escape(&m.barcode),
            json_escape(&m.primer),
            m.n_reads,
            m.template_len
        )?;
        write_u64_map(&mut w, &m.raw_len_counts)?;
        write!(w, ",\"regions\":[")?;
        for (i, rg) in m.regions.iter().enumerate() {
            if i > 0 {
                write!(w, ",")?;
            }
            write!(
                w,
                "{{\"idx\":{},\"start\":{},\"end\":{},\"span\":{},\"motifs\":\"{}\",\"unit\":{},\"k_left\":{},\"k_right\":{},\"n_missing\":{},\"counts_adj\":",
                rg.spec.idx,
                rg.spec.start,
                rg.spec.end,
                rg.spec.span,
                json_escape(&rg.spec.motifs),
                rg.spec.unit,
                rg.k_left,
                rg.k_right,
                rg.n_missing
            )?;
            write_i32_map(&mut w, &rg.counts_adj)?;
            write!(w, ",\"counts_ext\":")?;
            write_i32_map(&mut w, &rg.counts_ext)?;
            write!(w, ",\"counts_raw\":")?;
            write_i32_map(&mut w, &rg.counts_raw)?;
            write!(w, ",\"counts\":")?;
            write_i32_map(&mut w, &rg.counts)?;
            write!(w, "}}")?;
        }
        write!(w, "],\"vec_counts\":")?;
        write_vec_counts(&mut w, &m.vec_counts)?;
        writeln!(w, "}}")?;
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))?;
    Ok(())
}

fn prepare_out_dir(cli: &Cli) -> Result<()> {
    if cli.out_dir.exists() {
        if cli.force {
            let amp_dir = cli.out_dir.join("amplicut");
            if amp_dir.is_dir() {
                fs::remove_dir_all(&amp_dir).with_context(|| {
                    format!("cannot remove previous output {}", amp_dir.display())
                })?;
            } else if amp_dir.exists() {
                fs::remove_file(&amp_dir)
                    .with_context(|| format!("cannot remove {}", amp_dir.display()))?;
            }
            let calls = cli.out_dir.join("calls.tsv");
            if calls.exists() {
                fs::remove_file(&calls)
                    .with_context(|| format!("cannot remove {}", calls.display()))?;
            }
            let flanks = cli.out_dir.join("flanks.tsv");
            if flanks.exists() {
                fs::remove_file(&flanks)
                    .with_context(|| format!("cannot remove {}", flanks.display()))?;
            }
        }
    } else {
        fs::create_dir_all(&cli.out_dir)
            .with_context(|| format!("cannot create output directory {}", cli.out_dir.display()))?;
    }
    Ok(())
}

fn measure_task_mode(
    task: &LocusTask,
    template_params: &TemplateParams,
    measure_params: &MeasureParams,
) -> Result<(LocusMeasurement, Vec<flank::FlankRow>)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;
    let picked = template::pick_template(&seqs, template_params);
    let (template, hits) = match picked {
        Some(tmpl) => {
            let hits = ssr::find_ssr_hits(&tmpl).with_context(ctx)?;
            (Some(tmpl), hits)
        }
        None => (None, Vec::new()),
    };
    let mut rec = measure::measure_locus(&seqs, template.as_deref(), &hits, measure_params);
    rec.barcode = task.barcode.clone();
    rec.primer = task.primer.clone();
    let rows = match template.as_deref() {
        Some(tmpl) => flank::mode_flanks_from_measurement(&task.barcode, &task.primer, tmpl, &rec),
        None => Vec::new(),
    };
    Ok((rec, rows))
}

fn measure_task_prod(task: &LocusTask) -> Result<(LocusMeasurement, Vec<flank::FlankRow>)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;
    flank::discover_prod_v4t_d7(&seqs, &task.barcode, &task.primer).with_context(ctx)
}

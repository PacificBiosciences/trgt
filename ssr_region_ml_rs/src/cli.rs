//! Command-line argument parsing and argument-level validation.

use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use clap::{Parser, ValueEnum};

/// Flank-pair discovery strategy.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum FlankDiscovery {
    /// Default template + template-SSR discovery (existing behavior).
    #[value(name = "mode")]
    #[default]
    Mode,
    /// Per-amplicon allele-cluster consensus flank discovery (prod_v4t_d7).
    #[value(name = "prod_v4t_d7")]
    ProdV4tD7,
}

/// SSR-region panel-kernel genotyping from demultiplexed barcode FASTQ files.
#[derive(Debug, Parser)]
#[command(
    name = "ssr_region_ml_rs",
    version,
    about = "Pure-Rust SSR-region panel-kernel genotyping pipeline"
)]
pub struct Cli {
    /// Primer table (wide or long format; parsed by amplicut).
    #[arg(short = 'p', long, value_name = "FILE")]
    pub primers: PathBuf,

    /// Output directory. Must be empty unless --force is given.
    #[arg(short = 'o', long, value_name = "DIR")]
    pub out_dir: PathBuf,

    /// Allow writing into a non-empty output directory (only owned outputs
    /// `<out_dir>/amplicut`, `<out_dir>/calls.tsv`, and `<out_dir>/flanks.tsv`
    /// are replaced).
    #[arg(long)]
    pub force: bool,

    /// Optional path for per-locus measurement diagnostics (JSON Lines).
    #[arg(long, value_name = "FILE")]
    pub diagnostics: Option<PathBuf>,

    /// SSR flank discovery strategy (default: mode).
    #[arg(long, value_enum, default_value_t = FlankDiscovery::Mode)]
    pub flank_discovery: FlankDiscovery,

    /// Stage-2 read-level SSR repeat boundary normalization for
    /// `--flank-discovery mode` (default: on; set false to disable). Ignored
    /// by prod_v4t_d7.
    #[arg(long, value_name = "BOOL", default_value_t = true, action = clap::ArgAction::Set)]
    pub repeat_normalize: bool,

    /// Barcode FASTQ file(s) and/or directories (top level `.fastq` only).
    #[arg(required = true, value_name = "INPUT")]
    pub inputs: Vec<PathBuf>,
}

/// Parses CLI arguments via clap.
pub fn parse_args() -> Cli {
    Cli::parse()
}

impl Cli {
    /// Argument-level validation only; does not read FASTQ or primer contents.
    pub fn validate(&self) -> Result<()> {
        if self.out_dir.exists() {
            if !self.out_dir.is_dir() {
                bail!(
                    "output path exists and is not a directory: {}",
                    self.out_dir.display()
                );
            }
            let mut entries = std::fs::read_dir(&self.out_dir).with_context(|| {
                format!("cannot read output directory {}", self.out_dir.display())
            })?;
            if entries.next().is_some() && !self.force {
                bail!(
                    "output directory is not empty: {} (use --force to overwrite)",
                    self.out_dir.display()
                );
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeat_normalize_defaults_on_and_can_be_disabled() {
        let on = Cli::try_parse_from([
            "ssr_region_ml_rs",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "in.fastq",
        ])
        .unwrap();
        assert!(on.repeat_normalize);
        let off = Cli::try_parse_from([
            "ssr_region_ml_rs",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--repeat-normalize",
            "false",
            "in.fastq",
        ])
        .unwrap();
        assert!(!off.repeat_normalize);
    }
}

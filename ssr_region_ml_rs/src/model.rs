//! Shared data types passed between pipeline stages.
//!
//! This module contains data structures only; all business logic lives in the
//! stage modules.

use std::collections::BTreeMap;
use std::path::PathBuf;

/// One demultiplexed barcode FASTQ input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BarcodeFastq {
    pub barcode: String,
    pub path: PathBuf,
}

/// One SSR hit found in a locus template.
///
/// Coordinates are 0-based half-open `[start, end)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SsrHit {
    pub start: usize,
    pub end: usize,
    pub motif: String,
    pub unit: usize,
    pub reps: usize,
}

/// How an anchor is located in a read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnchorMode {
    /// Full anchored edlib search against the read.
    Anchor,
    /// Template prefix fallback (left side only).
    Prefix,
    /// Template suffix fallback (right side only).
    Suffix,
}

/// Specification of one SSR region on the locus template.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RegionSpec {
    pub idx: usize,
    pub start: usize,
    pub end: usize,
    pub span: usize,
    pub motifs: String,
    pub unit: usize,
    pub left_anchor: String,
    pub right_anchor: String,
    pub left_mode: AnchorMode,
    pub right_mode: AnchorMode,
    pub pad_l: usize,
    pub pad_r: usize,
    pub l_start_t: usize,
    pub r_start_t: usize,
}

/// Per-region measurement output for one locus.
#[derive(Clone, Debug, PartialEq)]
pub struct RegionMeasurement {
    pub spec: RegionSpec,
    pub k_left: i32,
    pub k_right: i32,
    pub counts_adj: BTreeMap<i32, u64>,
    pub counts_ext: BTreeMap<i32, u64>,
    pub counts_raw: BTreeMap<i32, u64>,
    pub counts: BTreeMap<i32, u64>,
    pub n_missing: u64,
}

/// Measurement output for one barcode x primer locus.
#[derive(Clone, Debug, PartialEq)]
pub struct LocusMeasurement {
    pub barcode: String,
    pub primer: String,
    pub n_reads: u64,
    pub template_len: usize,
    pub raw_len_counts: BTreeMap<usize, u64>,
    /// Per-region measurements in template order (`spec.idx == position`).
    pub regions: Vec<RegionMeasurement>,
    /// Joint observed length vectors across all regions (only reads with every
    /// region measured successfully). Empty when there is at most one region.
    pub vec_counts: BTreeMap<Vec<i32>, u64>,
}

/// Final zygosity classification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Zygosity {
    Hom,
    Het,
    NoCall,
}

/// Final genotype call for one barcode x primer locus.
#[derive(Clone, Debug, PartialEq)]
pub struct LocusCall {
    pub barcode: String,
    pub primer: String,
    pub genotype: String,
    pub zygosity: Zygosity,
    pub alleles: Option<Vec<i32>>,
    pub region_summary: String,
    pub phase_support: u64,
    pub n_reads: u64,
    pub n_regions: usize,
    pub template_len: usize,
}

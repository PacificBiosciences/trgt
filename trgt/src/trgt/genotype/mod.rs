mod consensus;
mod diploid;
pub mod genotype_cluster;
pub mod genotype_flank;
pub mod genotype_size;
pub mod genotype_ssr;
pub mod genotype_ssr_lrt;
mod gt;
mod haploid;
mod span_locater;
pub mod ssr_error_model;

pub use gt::{Gt, TrSize};
pub use span_locater::find_tr_spans;

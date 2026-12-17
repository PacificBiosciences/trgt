# ssr_region_ml_rs

Pure-Rust migration of `pipeline/ssr_region_ml`: SSR-region panel-kernel
genotyping from demultiplexed per-barcode FASTQ files and a primer table.

The Python package under `pipeline/ssr_region_ml` remains unchanged as the
behavioral reference and test baseline.

## Usage

```bash
ssr_region_ml_rs -p primers.csv -o out_dir barcode1.fastq barcode2.fastq
ssr_region_ml_rs -p primers.csv -o out_dir /path/to/demuxed_dir
ssr_region_ml_rs -p primers.csv -o existing_nonempty_dir --force input.fastq
ssr_region_ml_rs -p primers.csv -o out_dir --diagnostics diag.jsonl input.fastq
ssr_region_ml_rs -p primers.csv -o out_dir --flank-discovery prod_v4t_d7 input.fastq
ssr_region_ml_rs -p primers.csv -o out_dir --repeat-normalize false input.fastq
```

- `-p/--primers`: wide (`forward_name,forward_seq,reverse_name,reverse_seq`) or
  long (`name,forward,reverse`) primer table. Parsing is delegated to
  `amplicut::load_primers`; wide tables drop a trailing `F`/`f` from the
  forward primer name, and that canonical name is used for the `primer` column.
- `-o/--out_dir`: must be empty/non-existent unless `--force` is given.
  `--force` replaces only the outputs owned by this pipeline
  (`<out_dir>/amplicut`, `<out_dir>/calls.tsv`, and `<out_dir>/flanks.tsv`).
- `--flank-discovery`: SSR flank discovery strategy, `mode` (default, existing
  template + template-SSR discovery) or `prod_v4t_d7` (per-amplicon
  allele-cluster consensus discovery, built-in fixed profile).
- `--repeat-normalize <BOOL>`: enable/disable stage-2 read-level SSR repeat
  boundary normalization (default `true`). Applies to `--flank-discovery mode`
  only; `prod_v4t_d7` bypasses this measurement path and ignores the flag.
  Use `--repeat-normalize false` to reproduce stage-1 anchor counts.
- `--diagnostics`: optional path for a JSON Lines file with per-locus
  measurement histograms (`raw_len_counts`, per-region `counts_adj`,
  `counts_ext`, `counts_raw`, `counts`, and joint `vec_counts`).
- `INPUT...`: one or more FASTQ files or directories. Directories are scanned
  at the top level only; only ordinary `.fastq` files are used (no recursion,
  no `.gz`). Each barcode is the filename stem and must be safe/unique
  (`[A-Za-z0-9._-]`, not reserved, no case-insensitive duplicates).

## Output

`<out_dir>/calls.tsv` with one row per barcode x primer (including barcodes
with no reads):

```
sample	primer	genotype	zygosity	coordinate	n_reads	n_regions	template_len	phase_support	region_summary
```

`sample` is the barcode, `coordinate` is `ssr_region`. Rows are sorted by
`(sample, primer)`. Each called region in `region_summary` is formatted as
`R<idx>:<alleles>:<zygosity>:unit=<repeat_unit_motif>` (motif sequences, comma-separated when a region has multiple) (regions joined by `;`),
and `NO_SSR(whole)` rows are unchanged.

`<out_dir>/flanks.tsv` is always written (both flank-discovery modes) with one
row per accepted SSR flank pair, sorted by `(barcode, primer, region_id)`.
It has 37 columns:

```
barcode primer region_id left_flank right_flank support support_frac unit motif n_reads anchor_support_reads anchor_frac repeat_support_reads repeat_frac max_inter_purity cluster_support cluster_reads cluster_frac n_instances n_reliable_instances mode_detected ref_detected is_hard_candidate flank_source flank_len_l flank_len_r homology_ok homology_l homology_r locus_ms locus_me locus_lo locus_hi max_span rep_span span motif_norms
```

- `mode`: 25 bp template flanks immediately outside each measured region
  (`start-25..start`, `end..end+25`), `region_id={primer}_r{idx}`, with
  `span`, `unit`, `motif`, `n_reads` populated and prod-specific diagnostic
  columns left empty. Regions with either flank shorter than 8 bp are skipped.
- `prod_v4t_d7`: all 37 fields populated from per-`(barcode, primer)`
  allele-cluster consensus discovery. The profile parameters are fixed
  in-code; every amplicon is processed independently with no cross-amplicon
  state. `calls.tsv` `template_len` for this mode is the median read length
  (matching the Python e2e harness).

## Stage-2 read-level repeat boundary normalization

`--flank-discovery mode` keeps stage 1 unchanged (template selection, SSR hit
discovery, initial region specs, flanks, anchors and the anchor-based
interval `[l, r)`), then applies a read-level normalization before counting.
Enabled by default (`--repeat-normalize true`; set `false` to reproduce the
stage-1 anchor counts).  It is implemented in `src/normalize.rs` and
`src/measure.rs`:

- Only regions whose motif tokens (splitting on `;` or `,`, each optionally
  `MOTIFxREPS`) reduce to a single primitive cyclic rotation class (e.g. `AG`
  or `TCx4;CTx52`) and whose template region sequence is itself a high-purity
  tandem repeat (best-rotation match fraction >= 0.98) are eligible; the
  region span must also be a multiple of the unit. Multi-class/composite
  regions and malformed tokens (including `unit == 0`) fall back to originals.
- Around the measured interval `[l, r)` (window expanded by 24 bp each side),
  maximal exact runs matching any cyclic rotation of the primitive motif are
  found; runs shorter than 2 motif units are discarded. Runs touching the
  scan-window boundary are treated as potentially truncated and discarded so
  a clipped repeat length is never emitted as a complete tract.
- Non-overlapping runs are merged across gaps <= `max_gap_bp` (default 1 bp)
  with purity >= 0.75 when both sides are at least 2 units, allowing
  single-base indel/sequencing-error phase shifts inside long repeats while
  stopping at 2+ bp interruptions/flanks. The bridged gap base is included
  in the merged span before unit flooring. Overlapping runs are never merged.
- Each merged tract is floored to complete motif units (trimming partial /
  non-motif flank bases absorbed at measurement edges such as the S09 `ACAG`
  spacer, and keeping repeat units clipped by an anchor such as the S09 long
  read's trailing `AGAG`).
- The candidate with greatest overlap with `[l, r)` is selected; if it
  overlaps < 50% of the interval, changes length by < 1 full motif unit
  (treated as anchor jitter/stutter), or changes by > 30 bp, the original
  anchor-based length is used.
- `counts_adj`, `counts` and joint `vec_counts` use the normalized length;
  `counts_raw`/`counts_ext` keep the original anchor measurements. Genotype
  and zygosity kernel/decision logic is unchanged, and multi-region genotypes
  remain the phased sum of normalized region lengths.

Limitations: composite/multi-motif regions (e.g. `CAAx3;AAGAx6`) and
low-purity template regions are intentionally left at their stage-1 values;
homopolymer-rich flanks can still act as near-repeats; borderline het/hom
decisions can flip when normalization sharpens length peaks. The flag is
ignored by `prod_v4t_d7`, which uses its own measurement path.

## Fixed pipeline

1. **amplicut** (library, no external process): `split_multi=true`,
   `max_edits=2`, `normalize_orientation=true`, `trim_primer=false`,
   `min_read_q=20`, `min_inner_len=15`, `min_span=50`, `max_span=800`,
   `seed_len=12`, `workers=8`, `batch_size=20000`, `recursive=false`,
   `merge_by_primer=false`, `keep_unmatched=false`, progress disabled.
2. **Template**: exact sequence counts; candidates with count >=
   `max(5, 0.15 * max_count)`; longest, lexicographic tie-break; most-frequent
   fallback for low depth.
3. **SSR discovery**: `mode` uses the `hp_tr_finder` library (0.12.0):
   `2-3,3-3,4-3,5-3,6-3` with `dedup_nested(true)`. `prod_v4t_d7` uses the
   native Rust `find_ssr_hits_v09` k-mer finder, matching the Python
   `hp_tr_finder` 0.9.0 CLI behavior used to generate the reference candidates.
4. **Flank discovery**: `mode` uses template-SSR region specs; `prod_v4t_d7`
   runs exact-length clustering (count >= 3, max 12 clusters, length band
   0.5-1.5x modal length), majority consensus per cluster, SSR hit parsing
   (min SSR length 6, hit merge gap 12, locus merge gap 12), longest-supported
   reference selection (switch from modal length only when reference is at
   least 7 bp longer; frac 0.15, min reads 5), 25 bp flank extraction from the
   reference or allele consensus (min flank 8 bp), homology check (identity
   >= 0.75), and tiered read validation (12 bp anchors, repeat purity >= 0.75).
5. **Measurement** (`rsedlib`, edlib HW locations): flank anchors 24 bp,
   pad 6 bp, min anchor 8 bp, merge gap 12 bp, min SSR length 6 bp; with
   `--repeat-normalize true` (default for `mode`) each read's measured length
   is normalized to the canonical repeat tract (`src/normalize.rs`) before
   recording adjacent/extended/raw counts and joint per-read vectors across
   regions; `--repeat-normalize false` keeps the raw anchor-based counts.
6. **Kernel**: reference panel empirical deltas embedded at compile time
   (`src/panel_data.rs`, generated from the job8 reference-panel tables);
   copy interpolation sigma 2.5, tempering 0.8, floor 1e-4.
7. **Genotyping**: hom/het mixture likelihood with EM; LR >= 30, dlln >= 0.5
   (adjacent 0.4), minor fraction >= 0.15 (adjacent 0.4), minor reads >= 10;
   multi-region read-level phasing with posterior confidence `phase_conf=5`;
   `NO_SSR(whole)` fallback when no SSR regions are found.

All stage data stays in memory; no pickle or intermediate work files are
written.

## Code layout

| File | Responsibility |
|---|---|
| `src/model.rs` | Shared data structures |
| `src/cli.rs` | CLI parsing and argument validation |
| `src/inputs.rs` | Input expansion, FASTQ reading, primer names |
| `src/amplicut_stage.rs` | amplicut library adapter |
| `src/template.rs` | Deterministic template selection |
| `src/ssr.rs` | hp_tr_finder library adapter and native 0.9-compatible finder |
| `src/flank.rs` | Flank discovery (`prod_v4t_d7`, `mode` export) and `flanks.tsv` |
| `src/measure.rs` | Region specs and anchor measurement |
| `src/panel_data.rs` | Embedded reference panel data (generated) |
| `src/kernel.rs` | Interpolated/tempered/floored panel kernel |
| `src/genotype.rs` | Region model, decision, phasing, TSV output |
| `src/pipeline.rs` | Orchestration |
| `src/main.rs` | Binary entry point |
| `examples/corn_algorithm_driver.rs` | Development-time corn parity driver (not part of the CLI) |

## Tests and fixtures

```bash
cargo test
cargo clippy --all-targets -- -D warnings
cargo fmt --check
cargo tree
```

- Unit tests live in each module and compare against golden fixtures in
  `tests/fixtures/` generated from the Python baseline by
  `scripts/gen_fixtures.py`. `tests/fixtures/flank_cases.json` holds real corn
  amplicon cases for `prod_v4t_d7` field-for-field parity and is generated by
  development-time `scripts/gen_flank_fixtures.py`.
- `tests/fixtures/panel/` holds copies of the source panel TSVs; the
  `panel_data` tests verify the embedded tables match them row-for-row.
- `tests/e2e_pipeline.rs` drives synthetic FASTQ/primer inputs through the real
  amplicut, hp_tr_finder and rsedlib libraries and checks `calls.tsv` and
  `flanks.tsv` in both modes.
- `scripts/gen_panel_data.py` regenerates `src/panel_data.rs` from the
  development-time reference-panel TSVs. `scripts/validate_corn_parity.py`
  runs the full corn job08 two-run parity check into a fresh output directory
  (not part of `cargo test`): it uses `examples/corn_algorithm_driver.rs` to
  run the production `prod_v4t_d7` discovery/measurement/genotyping paths on
  the same pre-cut per-locus amplicut FASTQs as the Python reference (only the
  upstream amplicut stage is bypassed so the read set is identical), then
  compares all 37 `flanks.tsv` columns field-by-field, `calls.tsv` fields
  (ignoring the pre-existing Rust `region_summary` `:unit=` suffix for
  semantic comparison), and the eval742/all920 consistency summaries against
  the Python `prod_v4t_d7` reference outputs. Script paths are not used at
  runtime.

All modules and direct dependencies are pure Rust (`amplicut` 0.5.0,
`hp_tr_finder` 0.12.0 without `cli`, `rsedlib` 0.2.0, `clap`, `rayon`,
`anyhow`, `log`/`env_logger`; `serde_json` and `tempfile` are test-only). No
C/C++ build scripts, external CLI, or BLAS feature is used. `cargo tree` shows
only `amplicut`'s transitive `console`/`indicatif` stack pulling the `libc`
crate for terminal handling.

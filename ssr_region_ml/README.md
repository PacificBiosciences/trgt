# Fixed pipeline: SSR-region panel-kernel genotyping (`combined_best — SSR region`)

This is the frozen, task-compliant implementation of the `combined_best — SSR region`
strategy for SSR amplicon genotyping. It runs end-to-end from demultiplexed FASTQ
files + a primer table + the reference-panel empirical error distribution to
per-run SSR-region genotype calls and a two-run consistency report.

Validated output on the job08 corn data:
- 742 fixed evaluation loci, both runs called 742/742 (100%)
- Length consistency: **728/742 = 98.11%**
- Het/hom consistency: **741/742 = 99.87%**
- Genotype/zygosity calls are byte-for-byte identical (0 differences) to the
  experimental `combined_best` `calls_ssr_region_*.tsv` outputs on all 742 loci.

## Usage

```bash
cd /root/projects/ssrgt/pipeline/ssr_region_ml
python3 run_pipeline.py config.corn_job08.json
```

The default config writes to a new directory:

```
/root/projects/ssrgt/runs/job08_corn_genotyping_v4_ssr_region_ml/
```

The pipeline refuses to write into a non-empty output directory unless `--force`
is supplied; it never modifies existing files outside its output directory.

## Dependencies

- Python 3.11+ with `numpy`, `edlib`
- `amplicut` (CLI, crates.io)
- `hp_tr_finder` (CLI, crates.io)

## Workflow

```
per-run demuxed FASTQ
  └─ 1. amplicut                 primers kept, Q20, --max-edits 2, --split-multi per run
       └─ 2. templates.py        deterministic per-run template per locus:
                                 exact reads with count >= max(5, 0.15*max_count);
                                 longest, lexicographic tie-break
            └─ 3. hp_tr_finder   SSR hits on each run's templates:
                                 --unitAndRepeats 2-3,3-3,4-3,5-3,6-3 --dedupNested
                 └─ 4. measure.py  flank-anchor per-region read-length measurement
                                   (anchor_len 24, pad 6, min_ssr_len 6, merge_gap 12)
                      └─ 5. genotype.py
                                   reference-panel empirical kernel K(delta | unit, copy),
                                   copy-interpolated sigma 2.5, temper 0.8, floor 1e-4;
                                   hom/het mixture likelihood + EM;
                                   LR >= 30, dlln >= 0.5 (adjacent 0.4),
                                   minor_frac >= 0.15 (adjacent 0.40), minor reads >= 10;
                                   read-level multi-region phasing
                           └─ 6. compare.py
                                   length consistency + het/hom consistency report
```

Each run is processed independently using only its own reads and per-run
templates/regions/measurements. The only shared information across runs is the
reference-panel error kernel (`unit_copy_delta_distribution.tsv` /
`unit_copy_stats.tsv`).

## Fixed model parameters

| Stage | Parameter | Value |
|---|---|---|
| Template | count fraction / min count | 0.15 / 5 |
| hp_tr_finder | units and min repeats | `2-3,3-3,4-3,5-3,6-3` |
| Measure | min SSR length | 6 bp |
| Measure | merge gap | 12 bp |
| Measure | anchor length / pad / min anchor | 24 / 6 / 8 bp |
| Kernel | copy smoothing sigma | 2.5 |
| Kernel | tempering exponent | 0.8 |
| Kernel | tail floor | 1e-4 |
| Candidates | grid | auto repeat-unit if >=75% on grid, else integer |
| Candidates | support filter | >= max(2, 5% of reads) |
| Decision | LR threshold | 30 |
| Decision | per-read normalized `dlln = LR/(2n)` | 0.5 (adjacent: 0.4) |
| Decision | minor fraction | 0.15 (adjacent: 0.40) |
| Decision | minor read support | 10 |
| Decision | phasing posterior odds | e^5 (phase_conf=5) |

## Config

`config.corn_job08.json` defines two runs (`20261208_Run0001`,
`20261213_Run0001`), the primer table, sample sheet, reference panel tables,
output directory, and evaluation locus list (`job08_eval_loci.tsv`, 742 loci).

Per-run config fields:
- `name`: run name (must match a column in `sample_sheet.tsv`)
- `fastq_dir`: directory containing `<barcode>.fastq`
- `split_multi`: pass `--split-multi` to amplicut
- `amplicut_dir` (optional): reuse an existing amplicut directory read-only

## Outputs

Under `output_dir`:
- `amplicut/<run>/` — amplicut outputs per run
- `work/templates_<run>.fa`, `work/templates_<run>.gff`
- `work/measure_<run>.pkl` — per-region length histograms + read phasing vectors
- `calls/calls_<run>.tsv` — columns:
  `sample, primer, genotype, zygosity, coordinate, n_reads, n_regions,
   template_len, phase_support, region_summary`
  (`coordinate=ssr_region`; genotype values are summed SSR-region lengths in bp)
- `report/summary.json`, `report/consistency.tsv` — two-run comparison on the
  configured evaluation loci
- `pipeline_meta.json` — config snapshot, fixed parameters, output paths
- `logs/` — per-stage logs

## Code layout

- `run_pipeline.py` — orchestrator
- `scripts/common.py` — FASTQ/primer/sample-sheet helpers
- `scripts/kernel.py` — reference-panel empirical kernel
- `scripts/templates.py` — deterministic per-run template selection
- `scripts/measure.py` — anchor-based SSR-region length measurement
- `scripts/genotype.py` — mixture model, decision rules, multi-region phasing
- `scripts/compare.py` — two-run consistency evaluation
- `config.corn_job08.json` — fixed job08 configuration
- `sample_sheet.tsv` — sample ↔ barcode mapping for both runs
- `job08_eval_loci.tsv` — fixed 742 evaluation loci

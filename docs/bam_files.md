# TRGT evidence BAM files

The `.spanning.bam` file contains the reads TRGT used to genotype each repeat.
Despite its name, it includes both spanning reads, which cover the repeat and
both flanks, and flanking reads, which have an anchor on only one side.
`--disable-flanking-reads` excludes flanking reads from genotyping and BAM
output. This is the default with `--preset targeted`.

TRGT trims each read to the observed repeat sequence plus up to 50 bp on each
anchored side. Use `--output-flank-len` in `trgt genotype` to change this limit.
The `FL` tag records the flank lengths actually retained. For example, `50,0`
means the read retains 50 bp on the left and none on the right.

If you provide both `--reads` and `--fail-reads`, the BAM can contain reads
from either input. `--sample-name` changes the sample name in the VCF or BCF
but leaves the BAM read-group sample names unchanged.

## Sorting and indexing

Sort and index the BAM before opening it in a genome browser such as IGV or
using it with `trgt plot` or `trgt deepdive`:

```sh
samtools sort -o evidence.bam sample.spanning.bam
samtools index evidence.bam
```

## BAM tags

TRGT uses the following tags in addition to the standard
[SAM fields](https://samtools.github.io/hts-specs/):

- `TR:Z` — Repeat identifier from the input catalog
- `AL:i` — Allele assignment (`0` or `1`) in [TRGT allele order](vcf_files.md#allele-order),
  not phased haplotype order. Haploid calls use only `0`.
- `HP:i` — Haplotype (`1` or `2`), when retained
- `PS:i` — Phase set identifier from the input alignment, when retained.
  A read can carry `PS` even when the [VCF genotype is unphased](vcf_files.md#phasing).
- `SO:i` — Read start relative to the repeat start (negative = upstream)
- `EO:i` — Read end relative to the repeat end (positive = downstream)
- `FL:B:I` — Retained left and right flank lengths in bp, typically `50,50`
  for spanning reads and zero on the unanchored side for flanking reads
- `MC:B:C` — One methylation byte per CpG in `SEQ` order, indexed by the C
  position even if trimming removes the following G
- `rq:f` — Predicted read accuracy ([PacBio `rq` tag](https://pacbiofileformats.readthedocs.io/en/11.0/BAM.html#use-of-read-tags-for-per-read-information))

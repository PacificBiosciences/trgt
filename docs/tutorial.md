# Introductory tutorial

In this tutorial, you will learn the basics of TRGT by analyzing a tiny example
dataset included in this repository.

## Prerequisites

- Download the **6.0.0-rc1** Linux binary from the [TRGT releases page](https://github.com/PacificBiosciences/trgt/releases).
  Select the pre-release rather than the 5.1.0 stable release.
- Download the [example dataset](https://github.com/PacificBiosciences/trgt/tree/main/example)
- Install recent versions of `samtools` and `bcftools`

> Tip: Place the TRGT binary on your `PATH`, or run it with a relative path as
> shown in the commands below.

## Overview of the input files

The example directory provides three required files:

- `reference.fasta` – the reference assembly that TRGT uses for context
- `sample.bam` – HiFi reads aligned to that reference
- `repeat.bed` – tandem repeat definition catalog for genotyping

Each row in `repeat.bed` follows a BED-style layout with annotation tags in the
fourth column. For this example, the single entry looks like:

```bash
$ cat example/repeat.bed
chrA    10001    10061    ID=TR1;MOTIFS=CAG
```

`ID` names the locus (`TR1`) and `MOTIFS` lists the repeat unit(s).

## Genotyping repeats

To genotype the repeat, run:

```bash
./trgt genotype --genome example/reference.fasta \
       --repeats example/repeat.bed \
       --reads example/sample.bam \
       --output-prefix sample
```

Two primary outputs are created:

- `sample.vcf.gz` – genotypes and per-allele statistics
- `sample.spanning.bam` – retained spanning and one-sided flanking read evidence

The VCF genotype can also be influenced by one-sided flanking read evidence for
long repeats. Those retained flanking reads are included in `.spanning.bam` and
carry allele assignments in their `AL` tags.

For example, use `bcftools` to examine the first (and only) record of the VCF
file:

```bash
$ bcftools view --no-header sample.vcf.gz | head -n 1
chrA 10001 . CCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG CCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG . . TRID=TR1;END=10061;MOTIFS=CAG GT:AL:ALLR:SD:FD:MC:MS:AP:AM 1/1:33,33:30-39,31-34:15,14:0,1:11,11:0(0-33),0(0-33):1,1:.,.
```

TRGT prepends the base immediately before the repeat to `REF` and each `ALT`.
Here, `POS=10001` is the one-based position of that padding base (`C`) on
`chrA`. The repeat spans bases 10002 through 10061, inclusive, which corresponds
to the zero-based, half-open BED interval `[10001, 10061)`.

Excluding the padding base:

- The reference allele sequence of this repeat is
  CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG and contains 20
  copies of the `CAG` motif
- Both observed alleles have 11 copies of `CAG`, resulting in a homozygous
  non-reference call
- `ALLR=30-39,31-34` gives the observed repeat-length ranges among each slot's
  15 and 14 assigned spanning reads (`SD=15,14`), not confidence intervals.
  Although both consensus alleles are 33 bp long, the ranges differ because
  homozygous slots keep separate read assignments rather than pooling their
  reads. Different ranges alone do not establish haplotype-specific variation.
- `FD=0,1` reports one assigned flanking read in the second slot. Both slots
  therefore have 15 assigned reads in total (`SD` plus `FD`), but that flanking
  read does not contribute to `SD` or `ALLR`.

See [vcf_files.md](./vcf_files.md) for a detailed breakdown of the generated VCF files
and interpretation tips, and refer to [bam_files.md](./bam_files.md) for guidance on
interpreting the spanning BAM output and its per-read annotations.

## Sort and index the outputs

TRGT leaves both files unsorted. Sorting and indexing makes them compatible with
tools that expect coordinate order.

Sort and index the VCF:

```bash
bcftools sort -Oz -o sample.sorted.vcf.gz sample.vcf.gz
bcftools index sample.sorted.vcf.gz
```

Then sort and index the BAM:

```bash
samtools sort -o sample.spanning.sorted.bam sample.spanning.bam
samtools index sample.spanning.sorted.bam
```

At this point the outputs are ready for downstream filtering, visualization, or
integration with other variant calls.

## Visualizing a repeat

To visualize the repeat with the identifier "TR1", run:

```bash
./trgt plot --genome example/reference.fasta \
       --repeats example/repeat.bed \
       --vcf sample.sorted.vcf.gz \
       --spanning-reads sample.spanning.sorted.bam \
       --repeat-id TR1 \
       --image TR1.svg
```

The resulting `TR1.svg` can be opened directly in any modern browser or edited
in vector tools such as [Inkscape](https://inkscape.org/). The plot highlights
the motif sequence of each allele (blue) and the flanking sequence (green), and
stacks supporting reads underneath. For more details on interpreting plots,
continue with the [TRVZ plot walkthrough](./trvz-plots.md).

| <img src="figures/TR1.svg" width="800" alt="Read pileup for TR1 in the tutorial dataset"/> |
| :---: |
| TRGT pileup for `TR1`, showing the homozygous 11× CAG repeat with flanking context. |

## Deepdive on a repeat

When you need more in depth analysis on one locus, run the
`trgt deepdive` command:

```bash
./trgt deepdive --genome example/reference.fasta \
       --repeats example/repeat.bed \
       --vcf sample.sorted.vcf.gz \
       --spanning-reads sample.spanning.sorted.bam \
       --repeat-id TR1 \
       --output-prefix sample.TR1
```

In IGV Desktop, choose **File > Open Session** and open `sample.TR1.igv.xml`
to see the realigned reads and repeat boundaries on `TR1_0`. Select `TR1_1`
in the chromosome dropdown to inspect the second allele.
Keep the session beside the FASTA, BAM, BED, and their indexes if you move it.
If you need longer flanks, rerun `trgt genotype` with higher values for
`--flank-len` and `--output-flank-len`.

See the [deepdive guide](./deepdive.md) for advanced usage and a
walkthrough using *FMR1*.

# Using TRGT deepdive outputs

The `trgt deepdive` command is meant to facilitate locus-specific downstream
analysis after genotyping. The first step of such analyses often involves
re-aligning reads associated to each allele to their consensus sequences. For
this purpose, the command takes the outputs of `trgt genotype`, as well as the
reference and BED annotation, and realigns each read to its matching consensus
sequence. TRGT aligns the left flank, repeat and right flank separately, then
combines the three alignments into one BAM CIGAR. This keeps gaps from moving
across repeat boundaries. Within a block, several placements of a gap can have
the same optimal score.

The interface for the command looks like this:

```
trgt deepdive [OPTIONS] --genome <FASTA> --vcf <VCF> --repeats <REPEATS> --spanning-reads <SPANNING_READS> --repeat-id <REPEAT_ID> --output-prefix <OUTPUT_PREFIX>
```

Here `--genome` and `--repeats` are the same as in `trgt genotype` and `trgt plot`,
and `--spanning-reads` and `--vcf` are the outputs of `trgt genotype`.
Finally, specify which repeat should be realigned through the `--repeat-id`
flag. The name must match the name the repeat `ID`  in the fourth column of the
repeats BED file.

Deepdive adds these suffixes to `--output-prefix`:

| Suffix | Contents |
| --- | --- |
| `.fasta` | Allele consensus sequences with flanks, indexed by `.fasta.fai` |
| `.bam` | Reads aligned to their allele consensus, sorted and indexed by `.bam.bai` |
| `.bed` | Repeat and flank boundaries on each consensus |
| `.igv.xml` | [IGV Desktop](https://igv.org/doc/desktop/UserGuide/sessions/) session for these files |

In IGV Desktop, choose **File > Open Session** and select the `.igv.xml` file.
It loads the consensus FASTA as the reference and displays the reads and boundaries
on the first allele contig (`<repeat-id>_0`). For diploid calls, select
`<repeat-id>_1` in the chromosome dropdown to view and zoom the other allele.
To move or share the session, keep all six files together with their original names.

**NOTE**: The reference flank length is automatically calculated from the
largest actual per-side flank value in the `.spanning.bam` input. Each read's
potentially asymmetric values are stored in its `FL` tag and can be inspected
using `samtools view`. To request longer output flanks, rerun `trgt genotype` by
setting both `--flank-len` and `--output-flank-len`; the latter is a per-side
maximum, so an individual read can still contain fewer bases. The default
maximum is 50.

### Example: Allele-specific FMR1 methylation in the NA06968 cell line

This example concerns a repeat region in the *FMR1* gene. This is a CGG tandem
repeat in the X chromosome whose expansion is associated with Fragile-X
syndrome. The sample below is a
[PureTarget](https://www.pacb.com/technology/puretarget) dataset, which was
genotyped using `trgt genotype` with a flank length of 500 and the `--preset targeted` flag set.

The output BAM contains methylation information that can be visualized by IGV.
This allows individual CpGs to be queried. We recommend passing the outputs of
this command to
[pb-CpG-tools](https://github.com/PacificBiosciences/pb-CpG-tools) to genereate
pileup-level CpG methylation values.

In this example, the short allele is unmethylated in both flanks and tandem
repeat:

<img width="800px" src="figures/trgt-deepdive-igv-short.png"/>

Whereas the long allele is predominantly methylated, which is expected in FMR1
expansions with 200+ CGG motif units:

<img width="800px" src="figures/trgt-deepdive-igv-long.png"/>

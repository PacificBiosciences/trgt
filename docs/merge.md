# Merging TRGT VCFs

The `trgt merge` command can be used to merge TRGT VCFs into a single multi-sample
VCF.

## Input requirements

By default, inputs must be sorted and BGZF-compressed. VCF inputs need
`.tbi` or `.csi`, and BCF inputs need `.csi`. The two formats may be mixed.
`--no-index` also accepts uncompressed inputs and ignores companion indexes.
Each VCF record, including the last one, must end with a newline.
All inputs must be genotyped with the same repeat catalog and accessible on the
local filesystem. Inputs must be produced by TRGT 1.0.0 or later, as recorded in
their `##trgtVersion` header line. Older VCFs lack the padding base and are
rejected. Sample IDs must be unique across files. Rename duplicate samples
before merging.

## Output formatting

Omit `--output` or use `-o -` to stream results to standard output, by default
as uncompressed VCF. For file output, the extension (`.vcf`,
`.vcf.gz`, `.bcf`, `.bcf.gz`) will automatically determine both format and
compression unless you override it using `--output-type`.

Use `--print-header` to verify sample order and metadata without merging records. Samples keep the order
of the input files and the sample order within each file. `--write-index`
indexes a completed compressed file. VCF uses TBI or CSI depending on the
reference lengths. BCF uses CSI. When TRGT overwrites a VCF or BCF, it
removes the old `.tbi` and `.csi` files even without `--write-index`.
Standard output and uncompressed output have no companion index.

## How records are merged

TRGT merges records contig by contig. With indexed inputs, it follows the
first file's contig order and appends any new contigs in the order it
encounters them. You can limit the merge to specific contigs with
`--contig chr20,chrX`.

Records at the same position with the same `TRID` are merged into one record.
Their reference alleles and any shared, nonmissing INFO values must agree.
By default, TRGT logs a site error and skips the record. Use `--quit-on-errors`
to stop at the first error.

TRGT merges FORMAT fields sample by sample and fills in missing values for
samples absent from a site. It merges headers once up front and adds version
metadata unless you specify `--no-version`.

## Example usage

Merge three TRGT VCFs into one compressed VCF:

```bash
trgt merge \
  --vcf results/sample1.trgt.vcf.gz results/sample2.trgt.vcf.gz results/sample3.trgt.vcf.gz \
  --output cohort.trgt.vcf.gz
```

To stream sorted inputs and index the result, use a local file pattern.

```bash
trgt merge \
  --vcf results/*.vcf.gz \
  --output cohort.trgt.vcf.gz \
  --write-index \
  --no-index
```

Running the merge from a manifest file, while also limiting processing to chromosome 12:

```bash
trgt merge \
  --vcf-list cohort_vcfs.txt \
  --contig chr12 \
  --output cohort.chr12.trgt.vcf.gz
```

Here `cohort_vcfs.txt` is a plain text file with one VCF path per line. In this
file leading and trailing whitespace is ignored, blank lines are allowed, and
lines starting with `#` are treated as comments. Both relative and absolute
paths are accepted as long as they exist when the merge runs.

## Advanced usage

- `--threads N` sets the worker budget for input decoding and output
  compression (default 2). Workers are shared across all input files.
- `--no-index` streams sorted files with identical header contig order. TRGT
  still checks sort order while passing over excluded contigs.
- Both modes keep the input files open. Check `ulimit -Sn` before a large
  merge. For 5,000 inputs allow more than 5,000 descriptors for the files,
  output, and other resources. For example, use `ulimit -Sn 8192` if your
  hard limit allows it.

### Record matching and allele order

TRGT matches contigs by name. Different `TRID` values at one position produce
separate records in ID order. Each input may contain a given `TRID` only once
at that position.

The merged allele list starts with REF, followed by alternate alleles sorted by
length, then lexicographically by sequence. Within each sample, `AL`, `ALLR`,
`SD`, `FD`, `MC`, `MS`, `AP` and `AM` follow the called allele indexes in
ascending order. For example, if ALT changes from `ACCG,ACAA` to `ACAA,ACCG`,
`GT:SD` changes from `1|2:7,3` to `2|1:3,7`. Only phased `GT` follows haplotype
order.

### Custom fields

Custom FORMAT fields with `Number=A` or `Number=R` are remapped to the
merged ALT list or to REF followed by that list, respectively. `Number=G`
uses the [VCF genotype order](https://samtools.github.io/hts-specs/VCFv4.3.pdf)
for the sample's ploidy. For a no-call, `GT=.` denotes one missing allele
and `GT=./.` denotes two. New alleles and genotype combinations get missing
values. Other custom FORMAT
fields keep their input order.

### Compatibility with earlier merges

Merged files carry `##trgtMergeAlleleOrder=ascending-index` even with
`--no-version`. Older merges may have reordered equal-length alternate alleles
without moving their fields. For a phased call to two such alleles, the original
field order cannot be recovered from `GT`. Merge reports this as a site error
for unmarked multi-sample files and files identified as earlier merges. Rebuild
these files from the original single-sample calls.

## Troubleshooting

- A REF mismatch can mean the inputs used different references or catalogs.
- Conflicting header types, cardinalities and contig lengths always stop the
  merge, as do input decoding, sorting and output failures.
- If an index points beyond its data file, verify that the file is complete
  and regenerate the index from that file.
- For high memory use, try `--no-index` to avoid retaining input indexes.
  You can also merge smaller groups and then merge the resulting files.
  Keep the same catalog and sample order across groups.

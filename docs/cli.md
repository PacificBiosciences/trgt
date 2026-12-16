# Command-line interface of TRGT

Commands:

- `genotype`
- `plot`
- `merge`
- `validate`
- `deepdive`

Options:

- `-v, --verbose` Specify multiple times to increase verbosity level (e.g., -vv for more verbosity)
- `--color <COLOR>` Enable or disable color output in logging (always, auto, never); supports NO_COLOR/FORCE_COLOR environment variables [default: auto]
- `-h, --help` Print help
- `-V, --version` Print version

Most file input arguments accept remote URIs (`http://`, `https://`, `s3://`,
`gs://`). See [remote file support](remote_files.md) for details and
authentication tips.

## Environment variables

- `NO_COLOR` Set this environment variable to disable color output.
- `FORCE_COLOR` Set this environment variable to force color output.

For cloud storage and remote file access, additional environment variables are
available. See [remote file support](remote_files.md) for more details.

## Genotype command-line

Options:

- `-g, --genome <GENOME>` Indexed reference FASTA (plain or BGZF). This must be the same reference genome as the one used for read alignment. TRGT stops with an error before genotyping if a contig named in both the reference index and the `--reads` header has different lengths, or if the two share no contig names
- `-r, --reads <READS>` Coordinate-sorted, indexed BAM or CRAM with aligned HiFi reads
- `--fail-reads <FAIL_READS>` Optional indexed BAM or CRAM with fail reads. This disables the default `rq` filter unless `--min-read-quality` is set
- `-b, --repeats <REPEATS>` Repeat catalog in BED format (plain, gzip or BGZF)
- `-o, --output-prefix <OUTPUT_PREFIX>` Prefix for output files. TRGT generates an unsorted VCF file (`<OUTPUT_PREFIX>.vcf.gz`) and unsorted BAM file with pieces of HiFi reads overlapping the repeats (`<OUTPUT_PREFIX>.spanning.bam`)
- `-k, --karyotype <KARYOTYPE>` Sample karyotype (XX, XY, or a file path) [default: XX]
- `-t, --threads <THREADS>` Number of repeat-genotyping workers; fetch/phase and IO threads are additional [default: 1]
- `--preset <PRESET>` Parameter preset (wgs or targeted) [default: wgs]

Advanced:

- `--sample-name <SAMPLE_NAME>` Sample name for VCF or BCF output. If omitted, TRGT infers the name from the input reads or file stem
- `--flank-len <FLANK_LEN>` Minimum length of the flanking sequence [default: 250; must be at least 1]
- `--output-flank-len <FLANK_LEN>` Maximum flanking sequence to keep per anchored side in the evidence BAM [default: 50]
- `--disable-bam-output` Disable BAM output
- `-O, --output-type <OUTPUT_TYPE>` Write plain VCF (`v`), plain BCF (`u`), BGZF VCF (`z`, default), or BGZF BCF (`b`). Append a compression level from 0 to 12 to `z` or `b`, for example `-Oz3` or `-Ob12`. The default level is 7. This option does not change evidence BAM compression.
- `--max-depth <MAX_DEPTH>` Maximum locus depth [default: 250; targeted preset default: 10000]
- `--fetcher-threads <THREADS>` Number of alignment fetching and regional SNP inference workers, in addition to `--threads` [default: half the repeat-worker count, minimum 1, maximum 8]

Genotyping:

- `--enable-motif-healing` Enable motif-aware consensus healing [off by default].
- `--disable-run-length-profile` Use standard scoring for WGS instead of learning the sample’s error rates for homopolymer and dinucleotide repeat lengths.
- `--disable-hp-phasing` Ignore input `HP` and `PS` tags without disabling SNP evidence, which also leaves all output genotypes unphased [off by default]
- `--disable-local-snps` Disable regional inferred SNP support while retaining applicable HP evidence [off by default; on by default with `--preset targeted`]
- `--disable-flanking-reads` Exclude left- and right-flanking read evidence from candidate construction and likelihood scoring [off by default; on by default with `--preset targeted`]

Preset-dependent defaults:

- `--preset targeted` changes several defaults:
  - `--flank-len`: default becomes `200` (was `250`)
  - `--max-depth`: default becomes `10000` (was `250`)
  - Genotype prior: targeted runs omit the heterozygote penalty and reference allele bonus used in WGS.
  - Run-length error modeling: WGS learns homopolymer and dinucleotide error rates from the sample when enough data are available. Targeted runs never fit or use these profiles.
  - Advanced (hidden):
    - `--aln-scoring`: default becomes `1,0,1` (was `2,5,1`). Supply exactly three integer penalties: mismatch, gap open, gap extension. Mismatch and extension must be positive; gap open may be zero.
    - `--min-flank-id-frac`: default becomes `0.8` (was `0.7`). This is the required fraction of reference flank bases matched, greater than zero and at most one.
    - `--min-read-quality`: default becomes `-1.0` (was `0.98`)
  - `--disable-local-snps`: on by default, so regional SNP inference is skipped; HP evidence is still used
  - `--disable-flanking-reads`: on by default, so only spanning reads contribute to genotyping and evidence BAM output
- `--fail-reads` also changes `--min-read-quality` to `-1.0` unless `--min-read-quality` is specified explicitly.

## Plot command-line

Options:

- `-g, --genome <GENOME>` Indexed reference FASTA (plain or BGZF)
- `-b, --repeats <REPEATS>` Repeat catalog in BED format (plain, gzip or BGZF)
- `-f, --vcf <VCF>` VCF or BCF from TRGT
- `-r, --spanning-reads <SPANNING_READS>` Sorted, indexed evidence BAM or CRAM from TRGT
- `-i, --repeat-id <REPEAT_ID>` ID of the repeat to visualize
- `-o, --image <OUTPUT_PATH>` Output image path that ends with extension .pdf, .svg, or .png

Plotting:

- `--plot-type <PLOT_TYPE>` Two types of plots can be generated: allele plots and waterfall plots. Allele plots show alignments of reads to each repeat allele. Waterfall plots display unaligned repeat sequences without aligning them to the (consensus) allele. Waterfall plots are especially useful for QC of repeat calls and for visualization of mosaic expansions [default: allele]
- `--squished` Horizontally compress the plot; useful for visualization of high-coverage targeted data
- `--show <SHOW>` Either motifs (`motifs`) or methylation (`meth`) is visualized [default: motifs]
- `--font-family <FONT>` Font family to use for text elements [default: Roboto Mono]

Advanced:

- `--flank-len <FLANK_LEN>` Length of flanking regions [default: 50]
- `--max-allele-reads <MAX_READS>` Max number of reads per allele to plot, sampled across spanning and flanking reads

## Merge command-line

The `merge` subcommand currently requires local files.

Options:

- `--vcf <VCF>` Sorted, indexed BGZF VCF or BCF files to merge by default
- `--vcf-list <VCF_LIST>` Local manifest of VCF or BCF paths (one per line)
- `-o, --output <FILE>` Write output to a file, or use `-` for standard output [default: standard output]

Advanced:

- `-O, --output-type <OUTPUT_TYPE>` Write plain VCF (`v`), plain BCF (`u`), BGZF VCF (`z`), or BGZF BCF (`b`).
  Append a compression level from 0 to 12 to `z` or `b`, for example `-Oz3` or `-Ob12`. The default level is 7.
  Level 0 keeps BGZF framing and supports `--write-index`.
- `--skip-n <SKIP_N>` Skip the first N records
- `--process-n <PROCESS_N>` Only process N records
- `--print-header` Print only the merged header and exit
- `--force-single` Run even if there is only one file on input
- `--no-version` Do not append version and command line to the header
- `--quit-on-errors` Quit immediately on errors during merging
- `--contig <CONTIG>` Process only the specified contigs (comma-separated list)
- `-t, --threads <THREADS>` Workers shared across input decoding and output compression [default: 2]
- `--no-index` Stream sorted plain or compressed VCF or BCF files without opening indexes. All inputs must have identical contig order
- `-W, --write-index` Index a compressed output file after closing it. VCF uses TBI or CSI, and BCF uses CSI

## Validate command-line

Options:

- `-g, --genome <FASTA>` Indexed reference FASTA (plain or BGZF)
- `-b, --repeats <REPEATS>` Repeat catalog in BED format (plain, gzip or BGZF)

Advanced:

- `--flank-len <FLANK_LEN>` Length of flanking regions [default: 50]

## Deepdive command-line

Options:

- `-g, --genome <FASTA>` Indexed reference FASTA (plain or BGZF)
- `-f, --vcf <VCF>` VCF or BCF from `trgt genotype`
- `-b, --repeats <REPEATS>` Repeat catalog in BED format (plain, gzip or BGZF)
- `-r, --spanning-reads <SPANNING_READS>` Sorted, indexed evidence BAM or CRAM from `trgt genotype`
- `-i, --repeat-id <REPEAT_ID>` ID of the repeat to realign
- `-o, --output-prefix <OUTPUT_PREFIX>` Prefix for output files (`.fasta`, `.fasta.fai`, `.bed`, `.bam`, `.bam.bai` or `.bam.csi`, and `.igv.xml`)

# Remote file support

TRGT accepts local paths and `http://`, `https://`, `s3://`, and `gs://`
inputs. `gcs://` is an alias for `gs://`. Outputs are local. `merge`
requires local input files and can also write to standard output.

| Input | Formats | Required companions |
|-------|---------|---------------------|
| `--genome` | Plain or BGZF FASTA | `.fai`, plus `.gzi` for BGZF |
| `--reads`, `--fail-reads`, `--spanning-reads` | Coordinate-sorted BAM or CRAM | BAM needs `.bai` or `.csi`. CRAM needs `.crai` and the matching FASTA |
| `--repeats` | BED, plain, gzip, or BGZF | None |
| `--vcf` for `plot` and `deepdive` | VCF or BCF | Optional `.tbi` or `.csi` for BGZF VCF, `.csi` for BGZF BCF |

Place each index beside the data file. For example, `ref.fa.gz` needs
`ref.fa.gz.fai` and `ref.fa.gz.gzi`. TRGT tries `reads.bam.bai`, `reads.bai`,
`reads.bam.csi`, then `reads.csi`. CRAM accepts `reads.cram.crai` or
`reads.crai`. Some servers return `403 Forbidden` for missing files. TRGT
tries the next index name after a `403` or `404`. If all probes return
these codes, `plot` and `deepdive` can still stream variants. Required
indexes must be readable. A `401` or an index parsing error stops the search.

## How data is read

TRGT uses `object_store` for remote access. Local files use ordinary filesystem
reads. Remote access is experimental. Many small requests over a high-latency
link can be slow. Consider local copies for repeated analyses.

## HTTPS and credentials

HTTPS uses rustls and the platform trust store. On Linux, set `SSL_CERT_FILE`
to a trusted PEM bundle if your server uses a private certificate authority.
Keep certificate verification enabled. Use HTTPS for any request carrying
credentials.

TRGT accepts HTTP Basic credentials in a URL and passes signed HTTP query
parameters through to the server. Quote URLs in the shell. Index suffixes are
added to the path before the query. The **same query** must authorize the
companion requests. A signature scoped to just one object normally cannot do
that. Use a bucket URI with credentials that allow both files, or stage the
files locally.

TRGT removes URL user information, queries, and fragments from its diagnostics
and the commands it records. It rejects an explicit `--sample-name` that would
need redaction rather than changing the name.

### Amazon S3

Set `AWS_ACCESS_KEY_ID` and `AWS_SECRET_ACCESS_KEY`, plus `AWS_SESSION_TOKEN`
for temporary credentials. Static profiles are read from `~/.aws/credentials`
or `AWS_SHARED_CREDENTIALS_FILE`. Select one with `AWS_PROFILE`. Set
`AWS_REGION` to the bucket's region. To use a public bucket anonymously,
set `AWS_SHARED_CREDENTIALS_FILE=/dev/null`.

### Google Cloud Storage

Set `GOOGLE_APPLICATION_CREDENTIALS` to a service account JSON file or use
`gcloud auth application-default login` to create local application default
credentials. To read public objects anonymously, set `GOOGLE_SKIP_SIGNATURE=true`.

## Example

This example reads a public reference in `us-west-2`, a public BAM from Google
Cloud Storage, and a BED catalog from GitHub. It uses `--preset targeted` to
skip genome-wide calibration for this demonstration. For WGS analysis, omit
`--preset targeted`.

```sh
AWS_REGION=us-west-2 \
AWS_SHARED_CREDENTIALS_FILE=/dev/null \
GOOGLE_SKIP_SIGNATURE=true \
trgt genotype \
  --genome 's3://pacbio-hifi-human-wgs-reference/dataset/GRCh38/human_GRCh38_no_alt_analysis_set.fasta' \
  --reads 'gs://deepvariant/pacbio-case-study-testdata/HG003.pfda_challenge.35x.grch38.bam' \
  --repeats 'https://raw.githubusercontent.com/dashnowlab/STRchive/refs/heads/main/data/catalogs/STRchive-disease-loci.hg38.TRGT.bed' \
  --output-prefix tmp \
  --preset targeted \
  --threads 4 \
  -v
```

## Troubleshooting

- For a missing index, check the exact names above and ensure that all companions
  are readable with the same credentials.
- For an access denial, check credential expiry, bucket permissions and region.
  On S3, a missing index can look like an access denial if the caller
  cannot list the bucket.
- For a failed request, check the server certificate and range support. A
  truncated response, mismatched byte range or missing BGZF end marker may
  indicate a proxy or incomplete upload. Verify the files and indexes together.

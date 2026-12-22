# Repeat definitions

The repeat definition files are BED files containing repeat coordinates and
information about the repeat structure. The first three columns specify the
coordinates of the repeat region. The fourth column contains the following
mandatory fields:

- Repeat identifier (`ID`). The identifier must be globally unique.
- The comma-separated list of repeat motifs (`MOTIFS`) specifying all possible
  motifs that can appear in this region.

Other `KEY=VALUE` fields are ignored. Catalogs from earlier TRGT versions may
include a `STRUC` field, TRGT accepts and ignores it.

For example, consider this definition of tandem repeat:

```bash
chr4  3074876  3074966  ID=HTT;MOTIFS=CAG,CCG
```

The `HTT` repeat spans the zero-based, half-open BED interval
`[3074876, 3074966)` on `chr4`. Its motifs are `CAG` and `CCG`.

## Repeat boundaries

Use the interval you want TRGT to report. Extending the BED interval to
include flanking sequence changes the allele sequences and lengths you
are measuring.

For example, in `GTC[AAAAAAAAAA]CGT`, the brackets mark a 10 bp homopolymer.
With `--preset wgs`, TRGT can use `GTC` and `CGT` in the reference and in a
spanning read to locate the run. Neither flank counts toward the allele
length. If the run continues past a boundary, TRGT can use the full run
length for error correction while reporting only the part inside the interval.

## Choosing motifs

Avoid redundant motif sets when defining repeats. For example, motifs `C`, `ACC`,
and `ACCAC` are redundant because the sequence `ACCACC` can be decomposed as either
`ACC⋅ACC` or as `ACCAC⋅C`. In this situation the segmentation algorithm may pick one
decomposition over another simply because of the order in which motifs are
listed. That makes results harder to compare across samples or runs. To avoid
this issue, prefer a minimal, non-overlapping motif set.

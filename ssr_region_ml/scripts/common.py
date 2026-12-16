"""Shared helpers for the fixed SSR-region panel-kernel genotyping pipeline."""
import csv
import os
from collections import OrderedDict, Counter


def read_fastq_seqs(path):
    """Read sequences from a 4-line FASTQ file (or an empty list if missing)."""
    seqs = []
    if not path or not os.path.exists(path):
        return seqs
    with open(path) as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                seqs.append(line.strip())
    return seqs


def read_primer_names(path):
    """Read forward primer names from wide or long primer tables.

    Supports the corn-primer.csv wide layout (`forward_name,forward_seq,reverse_name,reverse_seq`)
    as well as 3-column tables (`name,forward,reverse`). Header rows are skipped.
    """
    names = []
    seen = set()
    with open(path, newline='') as f:
        sample = f.read(4096)
        f.seek(0)
        delim = ',' if sample.count(',') >= sample.count('\t') else '\t'
        for i, row in enumerate(csv.reader(f, delimiter=delim)):
            if not row or not row[0].strip():
                continue
            first = row[0].strip()
            if i == 0 and any(tok in first.lower() for tok in ('引物', 'primer', 'name')):
                continue
            if first.upper() in ('PRIMER', 'NAME'):
                continue
            if first not in seen:
                seen.add(first)
                names.append(first)
    return names


def read_sample_sheet(path, runs):
    """Return [(sample, {run_name: barcode})] in file order."""
    with open(path, newline='') as f:
        r = csv.DictReader(f, delimiter='\t')
        rows = []
        for row in r:
            sample = row['sample'].strip()
            bcodes = {run: row[run].strip() for run in runs}
            rows.append((sample, bcodes))
    return rows


def all_loci(sample_sheet_path, runs, primers):
    """Return all (sample, primer) combinations in deterministic order."""
    sheet = read_sample_sheet(sample_sheet_path, runs)
    return [(sample, primer) for sample, _ in sheet for primer in primers]


def build_barcode_maps(sample_sheet_path, runs):
    """Return {run_name: {sample: barcode}} and ordered sample list."""
    sheet = read_sample_sheet(sample_sheet_path, runs)
    maps = {run: {} for run in runs}
    samples = []
    for sample, bc in sheet:
        samples.append(sample)
        for run in runs:
            maps[run][sample] = bc[run]
    return maps, samples


def count_exact(seqs):
    return Counter(seqs)

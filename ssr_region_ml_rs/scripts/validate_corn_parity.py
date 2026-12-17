#!/usr/bin/env python3
"""Full corn job08 two-run parity validation for `prod_v4t_d7`.

Not part of `cargo test`.  Runs the pure-Rust production algorithm on the
same per-locus amplicut FASTQ files used by the Python reference (via the
development example `examples/corn_algorithm_driver.rs`; only the amplicut
stage is bypassed) and compares, per run:

  * `flanks.tsv` candidate pairs field-by-field (all 37 columns) against the
    Python `prod_v4t_d7` candidate output (+ locus_lo/locus_hi from aux);
  * `calls.tsv` against the Python e2e prod_v4t_d7 calls (Rust region_summary
    additionally carries its pre-existing `:unit=...` suffix, which is
    stripped before semantic comparison);
  * eval742 and all920 two-run consistency summaries produced by
    `ssr_region_ml/scripts/compare.py` against the Python reference summaries.

Outputs are written to a fresh directory (`--out-dir` must not be non-empty)
and never overwrite existing runs.
"""
import argparse
import csv
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.dirname(HERE)
REPO = os.path.dirname(MANIFEST)

AMPLICUT_BASE = os.path.join(REPO, "runs", "job08_corn_genotyping", "amplicut")
CLUSTER_BASE = os.path.join(REPO, "runs", "job08_flank_methods", "cluster_consensus")
PY_CAND = os.path.join(CLUSTER_BASE, "runs", "prod_v4t_d7_{run}.tsv")
PY_AUX = os.path.join(CLUSTER_BASE, "runs", "prod_v4t_d7_{run}.aux.tsv")
PY_E2E = os.path.join(CLUSTER_BASE, "eval_longref", "prod_v4t_d7", "e2e")
PY_CALLS = os.path.join(PY_E2E, "calls", "calls_{run}.tsv")
PY_REPORT = os.path.join(PY_E2E, "report")

SHEET = os.path.join(REPO, "ssr_region_ml", "sample_sheet.tsv")
PRIMER_CSV = "/data1/ccs_data/2026Q4-tianchengweilai/corn-primer.csv"
EVAL_LOCI = os.path.join(REPO, "ssr_region_ml", "job08_eval_loci.tsv")
COMPARE_PY = os.path.join(REPO, "ssr_region_ml", "scripts", "compare.py")

RUNS = ["20261208_Run0001", "20261213_Run0001"]

FLANK_COLUMNS = [
    "barcode", "primer", "region_id", "left_flank", "right_flank",
    "support", "support_frac", "unit", "motif", "n_reads",
    "anchor_support_reads", "anchor_frac", "repeat_support_reads", "repeat_frac",
    "max_inter_purity", "cluster_support", "cluster_reads", "cluster_frac",
    "n_instances", "n_reliable_instances", "mode_detected", "ref_detected",
    "is_hard_candidate", "flank_source", "flank_len_l", "flank_len_r",
    "homology_ok", "homology_l", "homology_r", "locus_ms", "locus_me",
    "locus_lo", "locus_hi", "max_span", "rep_span", "span", "motif_norms",
]

UNIT_SUFFIX_RE = re.compile(r":unit=[^;]*")


def load_tsv(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        return list(reader), list(reader.fieldnames or [])


def load_sample_sheet(path):
    rows, _ = load_tsv(path)
    samples = []
    sample_to_barcode = {r: {} for r in RUNS}
    barcode_to_sample = {r: {} for r in RUNS}
    for row in rows:
        sample = row["sample"].strip()
        samples.append(sample)
        for run in RUNS:
            bc = row[run].strip()
            sample_to_barcode[run][sample] = bc
            barcode_to_sample[run][bc] = sample
    return samples, sample_to_barcode, barcode_to_sample


def load_primers(path):
    names = []
    seen = set()
    with open(path, newline="") as f:
        sample = f.read(4096)
        f.seek(0)
        delim = "," if sample.count(",") >= sample.count("\t") else "\t"
        for i, row in enumerate(csv.reader(f, delimiter=delim)):
            if not row or not row[0].strip():
                continue
            first = row[0].strip()
            if i == 0 and any(tok in first.lower() for tok in ("引物", "primer", "name")):
                continue
            if first.upper() in ("PRIMER", "NAME"):
                continue
            if first not in seen:
                seen.add(first)
                names.append(first)
    return names


def build_driver(log_path):
    cmd = ["cargo", "build", "--release", "--example", "corn_algorithm_driver",
           "--manifest-path", os.path.join(MANIFEST, "Cargo.toml")]
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        raise SystemExit(f"cargo build failed ({proc.returncode}); see {log}")


def compare_flanks(run, rust_dir, sample_to_barcode):
    rust_path = os.path.join(rust_dir, "flanks.tsv")
    py_path = PY_CAND.format(run=run)
    aux_path = PY_AUX.format(run=run)
    rust_rows, rust_header = load_tsv(rust_path)
    if rust_header != FLANK_COLUMNS:
        return {
            "passed": False,
            "error": f"unexpected Rust flanks header: {rust_header}",
        }, []
    py_rows, _ = load_tsv(py_path)
    aux_rows, _ = load_tsv(aux_path)

    s2bc = sample_to_barcode[run]
    aux_by_key = {}
    for row in aux_rows:
        if row.get("accepted", "") != "1":
            continue
        key = (s2bc[row["sample"].strip()], row["primer"].strip(),
               row["region_id"].strip())
        if key in aux_by_key:
            return {
                "passed": False,
                "error": f"duplicate Python aux key: {key}",
            }, []
        aux_by_key[key] = row

    py_by_key = {}
    py_fields = [c for c in (py_rows[0].keys() if py_rows else [])
                 if c not in ("run", "sample")]
    missing_aux = []
    for row in py_rows:
        key = (s2bc[row["sample"].strip()], row["primer"].strip(),
               row["region_id"].strip())
        if key in py_by_key:
            return {
                "passed": False,
                "error": f"duplicate Python candidate key: {key}",
            }, []
        expected = {f: row.get(f, "") for f in py_fields}
        expected["barcode"] = key[0]
        aux = aux_by_key.get(key)
        if aux is None:
            missing_aux.append(key)
            expected["locus_lo"] = ""
            expected["locus_hi"] = ""
        else:
            expected["locus_lo"] = aux.get("locus_lo", "")
            expected["locus_hi"] = aux.get("locus_hi", "")
        py_by_key[key] = expected

    rust_by_key = {}
    for row in rust_rows:
        key = (row["barcode"], row["primer"], row["region_id"])
        if key in rust_by_key:
            return {
                "passed": False,
                "error": f"duplicate Rust flank key: {key}",
            }, []
        rust_by_key[key] = row

    extra = sorted(set(rust_by_key) - set(py_by_key))
    missing = sorted(set(py_by_key) - set(rust_by_key))
    diffs = []
    for key in sorted(set(rust_by_key) & set(py_by_key)):
        got = rust_by_key[key]
        exp = py_by_key[key]
        for col in FLANK_COLUMNS:
            if got.get(col, "") != exp.get(col, ""):
                diffs.append((key[0], key[1], key[2], col,
                              got.get(col, ""), exp.get(col, "")))
    passed = not extra and not missing and not diffs and not missing_aux
    summary = {
        "passed": passed,
        "rust_rows": len(rust_rows),
        "python_rows": len(py_rows),
        "extra_in_rust": len(extra),
        "missing_in_rust": len(missing),
        "field_diffs": len(diffs),
        "missing_aux_rows": len(missing_aux),
        "extra_examples": [list(k) for k in extra[:10]],
        "missing_examples": [list(k) for k in missing[:10]],
        "field_diff_examples": [
            {"barcode": d[0], "primer": d[1], "region_id": d[2],
             "column": d[3], "rust": d[4], "python": d[5]}
            for d in diffs[:20]
        ],
    }
    return summary, diffs


def map_rust_calls(run, rust_dir, barcode_to_sample, out_path):
    rust_rows, header = load_tsv(os.path.join(rust_dir, "calls.tsv"))
    mapped = []
    unknown = set()
    for row in rust_rows:
        bc = row["sample"]
        sample = barcode_to_sample[run].get(bc)
        if sample is None:
            unknown.add(bc)
            continue
        row = dict(row)
        row["sample"] = sample
        mapped.append(row)
    mapped.sort(key=lambda r: (r["sample"], r["primer"]))
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(mapped)
    return mapped, header, sorted(unknown)


def compare_calls(run, rust_mapped, rust_header, py_path):
    py_rows, py_header = load_tsv(py_path)
    if rust_header != py_header:
        return {
            "passed": False,
            "error": f"calls header differs: rust={rust_header} python={py_header}",
        }
    rk = {(r["sample"], r["primer"]): r for r in rust_mapped}
    pk = {(r["sample"], r["primer"]): r for r in py_rows}
    key_diff = len(set(rk) ^ set(pk))
    semantic_diffs = []
    raw_region_summary_diffs = 0
    for key in sorted(set(rk) & set(pk)):
        got, exp = rk[key], pk[key]
        for col in py_header:
            g = got.get(col, "")
            e = exp.get(col, "")
            if col == "region_summary":
                if g != e:
                    raw_region_summary_diffs += 1
                if UNIT_SUFFIX_RE.sub("", g) != e:
                    semantic_diffs.append((key[0], key[1], col, g, e))
            elif g != e:
                semantic_diffs.append((key[0], key[1], col, g, e))
    passed = key_diff == 0 and not semantic_diffs
    return {
        "passed": passed,
        "rust_rows": len(rust_mapped),
        "python_rows": len(py_rows),
        "key_diffs": key_diff,
        "semantic_field_diffs": len(semantic_diffs),
        "raw_region_summary_unit_diffs": raw_region_summary_diffs,
        "semantic_diff_examples": [
            {"sample": d[0], "primer": d[1], "column": d[2],
             "rust": d[3], "python": d[4]}
            for d in semantic_diffs[:20]
        ],
    }


def run_compare(calls1, calls2, loci, out_dir, run1, run2, log_path):
    os.makedirs(out_dir, exist_ok=True)
    cmd = [sys.executable, COMPARE_PY, "--calls1", calls1, "--calls2", calls2,
           "--out-dir", out_dir, "--run1", run1, "--run2", run2,
           "--loci", loci]
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        raise SystemExit(f"compare.py failed ({proc.returncode}); see {log_path}")
    with open(os.path.join(out_dir, "summary.json")) as f:
        return json.load(f)


def compare_eval(name, rust_summary, py_summary):
    keys = sorted(set(rust_summary) | set(py_summary))
    diffs = {k: {"rust": rust_summary.get(k), "python": py_summary.get(k)}
             for k in keys if rust_summary.get(k) != py_summary.get(k)}
    return {
        "passed": not diffs,
        "rust": rust_summary,
        "python": py_summary,
        "diffs": diffs,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True,
                    help="fresh output directory (must not be non-empty)")
    args = ap.parse_args()
    out_dir = os.path.abspath(args.out_dir)
    if os.path.exists(out_dir):
        if not os.path.isdir(out_dir):
            raise SystemExit(f"out-dir exists and is not a directory: {out_dir}")
        if os.listdir(out_dir):
            raise SystemExit(f"out-dir exists and is non-empty: {out_dir}")
    else:
        os.makedirs(out_dir)
    logs = os.path.join(out_dir, "logs")
    driver_base = os.path.join(out_dir, "driver")
    compare_base = os.path.join(out_dir, "compare")
    for d in (logs, driver_base, compare_base):
        os.makedirs(d, exist_ok=True)

    for path in (SHEET, PRIMER_CSV, EVAL_LOCI, COMPARE_PY):
        if not os.path.exists(path):
            raise SystemExit(f"required input not found: {path}")

    samples, sample_to_barcode, barcode_to_sample = load_sample_sheet(SHEET)
    primers = load_primers(PRIMER_CSV)
    build_driver(os.path.join(logs, "build_driver.log"))
    driver_bin = os.path.join(MANIFEST, "target", "release", "examples",
                              "corn_algorithm_driver")
    if not os.path.isfile(driver_bin):
        raise SystemExit(f"driver binary not built: {driver_bin}")

    summary = {"out_dir": out_dir, "runs": {}, "passed": True}
    mapped_calls = {}
    for run in RUNS:
        run_in = os.path.join(driver_base, run)
        run_out = os.path.join(run_in, "out")
        os.makedirs(run_out, exist_ok=True)
        barcodes = sorted(set(sample_to_barcode[run].values()))
        barcodes_path = os.path.join(run_in, "barcodes.txt")
        with open(barcodes_path, "w") as f:
            f.write("\n".join(barcodes) + "\n")
        amp_dir = os.path.join(AMPLICUT_BASE, run)
        log_path = os.path.join(logs, f"driver_{run}.log")
        cmd = [driver_bin, "--amp-dir", amp_dir, "--primers", PRIMER_CSV,
               "--barcodes", barcodes_path, "--out-dir", run_out]
        with open(log_path, "w") as log:
            proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode != 0:
            raise SystemExit(f"driver failed for {run} ({proc.returncode}); "
                             f"see {log_path}")

        flank_summary, flank_diffs = compare_flanks(
            run, run_out, sample_to_barcode)
        mapped_path = os.path.join(compare_base, f"rust_calls_{run}_mapped.tsv")
        mapped, header, unknown_barcodes = map_rust_calls(
            run, run_out, barcode_to_sample, mapped_path)
        calls_summary = compare_calls(
            run, mapped, header, PY_CALLS.format(run=run))
        if unknown_barcodes:
            calls_summary["passed"] = False
            calls_summary["unknown_barcodes"] = unknown_barcodes
        mapped_calls[run] = mapped_path
        summary["runs"][run] = {
            "flanks": flank_summary,
            "calls": calls_summary,
        }
        if not flank_summary.get("passed") or not calls_summary.get("passed"):
            summary["passed"] = False
        if flank_diffs:
            diff_path = os.path.join(compare_base, f"flank_diffs_{run}.tsv")
            with open(diff_path, "w", newline="") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(["barcode", "primer", "region_id", "column",
                            "rust", "python"])
                w.writerows(flank_diffs)

    all_loci_path = os.path.join(compare_base, "all_loci.tsv")
    with open(all_loci_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "primer"])
        for sample in samples:
            for primer in primers:
                w.writerow([sample, primer])

    run1, run2 = RUNS
    for name, loci in (("eval742", EVAL_LOCI), ("all920", all_loci_path)):
        rust_summary = run_compare(
            mapped_calls[run1], mapped_calls[run2], loci,
            os.path.join(compare_base, name),
            run1, run2, os.path.join(logs, f"compare_{name}.log"))
        with open(os.path.join(PY_REPORT, name, "summary.json")) as f:
            py_summary = json.load(f)
        result = compare_eval(name, rust_summary, py_summary)
        summary[name] = result
        if not result["passed"]:
            summary["passed"] = False

    with open(os.path.join(out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(summary, indent=2, sort_keys=True))
    sys.exit(0 if summary["passed"] else 1)


if __name__ == "__main__":
    main()

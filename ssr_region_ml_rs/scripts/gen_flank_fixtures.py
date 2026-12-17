#!/usr/bin/env python3
"""Development-time generator for prod_v4t_d7 golden fixtures.

Uses the validated Python cluster_consensus pipeline and the e2e flank
measurement harness on three small real corn amplicons, and writes
tests/fixtures/flank_cases.json.  Not used at runtime.
"""
import csv
import json
import os
import sys
import tempfile
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(MANIFEST, ".."))
sys.path.insert(0, os.path.join(REPO, "runs", "job08_flank_methods", "cluster_consensus"))
sys.path.insert(0, os.path.join(REPO, "runs", "job08_flank_validation"))
sys.path.insert(0, os.path.join(REPO, "runs", "job08_flank_methods", "e2e"))

import cluster_pipeline as cp
import flank_common as fc
import run_e2e

FIX = os.path.join(MANIFEST, "tests", "fixtures")
AMP = os.path.join(REPO, "runs", "job08_corn_genotyping", "amplicut")

CFG = cp.default_cfg()
CFG.update({
    "cluster_mode": "exact", "len_tol": 0, "identity_thresh": 0.98,
    "min_cluster_reads": 3, "min_cluster_frac": 0.0, "max_clusters": 12,
    "length_band_lo": 0.5, "length_band_hi": 1.5,
    "hit_merge_gap": 12, "locus_merge_gap": 12, "min_ssr_len": 6,
    "merge_method": "star", "flank_len": 25, "min_flank_len": 8,
    "anchor_len": 12, "require_flank_homology": False,
    "homology_min_identity": 0.75, "reliable_min_reads": 5,
    "reliable_min_frac": 0.02, "rep_select": "reliable_then_count",
    "canonical_ref": "v4_template", "ref_scope": "coordinate",
    "ref_frac": 0.15, "ref_min_reads": 5, "ref_min_len_delta": 7,
    "boundary_mode": "ref", "hard_flank_source": "allele",
    "include_hard": True, "validation": "tiered",
    "repeat_purity_min": 0.75, "repeat_top_inters": 12,
    "anchor_mismatch_validation": 0, "return_seq": False,
})

COLS = [
    "barcode", "primer", "region_id", "left_flank", "right_flank",
    "support", "support_frac", "unit", "motif", "n_reads",
    "anchor_support_reads", "anchor_frac", "repeat_support_reads", "repeat_frac",
    "max_inter_purity", "cluster_support", "cluster_reads", "cluster_frac",
    "n_instances", "n_reliable_instances", "mode_detected", "ref_detected",
    "is_hard_candidate", "flank_source", "flank_len_l", "flank_len_r",
    "homology_ok", "homology_l", "homology_r", "locus_ms", "locus_me",
    "locus_lo", "locus_hi", "max_span", "rep_span", "span", "motif_norms",
]


def run_case(name, run, sample, primer, barcode):
    path = os.path.join(AMP, run, f"{barcode}__{primer}.fastq")
    reads = fc.read_fastq(path)
    with tempfile.TemporaryDirectory() as td:
        with open(path) as src, open(os.path.join(td, "x.fastq"), "w") as dst:
            dst.write(src.read())
        amp_path = os.path.join(td, "x.fastq")
        mode_len, clusters = cp.cluster_reads(reads, CFG)
        amp = {
            "aid": 0, "run": run, "sample": sample, "barcode": barcode,
            "primer": primer, "path": amp_path, "n_reads": len(reads),
            "mode_len": mode_len, "clusters": clusters,
            "v4_template_len": cp.pick_v4_template_len(reads, 0.15, 5),
        }
        with tempfile.TemporaryDirectory() as td2:
            fa = os.path.join(td2, "c.fa")
            gff = os.path.join(td2, "c.gff")
            with open(fa, "w") as f:
                for ci, c in enumerate(clusters):
                    f.write(f">amp0_c{ci}\n{c['consensus']}\n")
            subprocess.run(
                ["hp_tr_finder", "ref", fa, "--unitAndRepeats", cp.TR_UNITS,
                 "-o", gff, "--dedupNested"],
                check=True, capture_output=True)
            regs_all = cp.parse_gff(gff, merge_gap=CFG["hit_merge_gap"],
                                    min_ssr_len=CFG["min_ssr_len"])
        regs_by_cidx = {}
        for hdr, regs in regs_all.items():
            if hdr.startswith("amp0_c"):
                regs_by_cidx[int(hdr.split("_c", 1)[1])] = regs
        cand_rows, _aux, _ = cp.phase_b_job((amp, regs_by_cidx, CFG))
        flanks = []
        for d in cand_rows:
            row = {k: d.get(k, "") for k in COLS}
            row["barcode"] = "bc1"
            row["primer"] = primer
            row["support_frac"] = f"{d['anchor_frac']:.4f}"
            row["anchor_frac"] = f"{d['anchor_frac']:.4f}"
            row["repeat_frac"] = f"{d['repeat_frac']:.4f}"
            row["cluster_frac"] = f"{d['cluster_frac']:.4f}"
            row["max_inter_purity"] = f"{d['max_inter_purity']:.3f}"
            row["homology_l"] = f"{d['homology_l']:.2f}" if isinstance(d["homology_l"], float) else d["homology_l"]
            row["homology_r"] = f"{d['homology_r']:.2f}" if isinstance(d["homology_r"], float) else d["homology_r"]
            row["span"] = d["rep_span"]
            flanks.append({k: str(row[k]) for k in COLS})
        flanks.sort(key=lambda r: r["region_id"])
        # measurement expected from the e2e harness
        meas_rows = [{
            "left_flank": r["left_flank"], "right_flank": r["right_flank"],
            "unit": int(r["unit"]), "motif": r["motif"],
            "span": int(r["span"]), "region_id": r["region_id"],
        } for r in flanks]
        cfg_meas = {"anchor_len": 24, "min_anchor": 8, "k_frac": 0.25,
                    "pad": 6, "max_region_len": 1500}
        got = run_e2e.measure_locus_task((run, sample, primer, amp_path, meas_rows, cfg_meas))
        def pairs(m):
            return [[int(k), int(v)] for k, v in sorted(m.items())]
        exp_regions = []
        for rg in got["regions"]:
            exp_regions.append({
                "spec": {
                    "idx": rg["idx"], "start": rg["start"], "end": rg["end"],
                    "span": rg["span"], "motifs": rg["motifs"], "unit": rg["unit"],
                    "left_anchor": rg["left_anchor"], "right_anchor": rg["right_anchor"],
                    "pad_l": rg["pad_l"], "pad_r": rg["pad_r"],
                },
                "k_left": rg["k_left"], "k_right": rg["k_right"],
                "counts_adj": pairs(rg["counts_adj"]),
                "counts_ext": pairs(rg["counts_ext"]),
                "counts_raw": pairs(rg["counts_raw"]),
                "counts": pairs(rg["counts"]),
                "n_missing": rg["n_missing"],
            })
        expected = {
            "n_reads": got["n_reads"],
            "template_len": got["template_len"],
            "raw_len_counts": pairs(got["raw_len_counts"]),
            "regions": exp_regions,
            "vec_counts": [{"vec": [int(x) for x in v], "count": int(c)}
                           for v, c in sorted((tuple(v), c) for v, c in got["vec_counts"].items())],
        }
        return {
            "name": name,
            "barcode": "bc1", "primer": primer,
            "reads": reads,
            "flanks": flanks,
            "measurement": expected,
        }


def main():
    cases = [
        run_case("corn_hard_9reads", "20261213_Run0001", "S01", "PM34F",
                 "Adaptor-barcode201-0"),
        run_case("corn_multi_4regions", "20261213_Run0001", "S15", "PM39F",
                 "Adaptor-barcode215-0"),
        run_case("corn_single_read", "20261208_Run0001", "S20", "PM37F",
                 "Adaptor-barcode269-2"),
    ]
    path = os.path.join(FIX, "flank_cases.json")
    with open(path, "w") as f:
        json.dump(cases, f, indent=1, sort_keys=True)
        f.write("\n")
    print("wrote", path, os.path.getsize(path), "cases", len(cases))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Fixed pipeline: SSR-region panel-kernel ML/LRT genotyping.

Implements the task-compliant `combined_best — SSR region` strategy:

  demuxed per-barcode FASTQ
    -> amplicut (primers kept; per-run split-multi)
    -> deterministic per-run template selection
    -> hp_tr_finder SSR discovery
    -> flank-anchor per-region read-length measurement
    -> reference-panel empirical-kernel hom/het mixture model
    -> per-run genotype calls (SSR-region bp)
    -> optional two-run consistency report

Each run is processed independently; only the reference-panel error table is
shared.  No existing files outside `output_dir` are modified.

Usage:
    python3 run_pipeline.py config.corn_job08.json
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, 'scripts')


def load_config(path):
    with open(path) as f:
        cfg = json.load(f)
    cfg['_config_dir'] = os.path.dirname(os.path.abspath(path))
    return cfg


def resolve_path(path, base):
    if not path:
        return path
    if os.path.isabs(path):
        return path
    return os.path.normpath(os.path.join(base, path))


def check_absent_or_force(path, force, what):
    if os.path.exists(path) and not force:
        raise SystemExit(f'{what} already exists: {path} (use --force to overwrite)')


def read_sample_sheet(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def run_cmd(cmd, log_path=None):
    print('[stage]', ' '.join(map(str, cmd)))
    kwargs = {}
    if log_path:
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        kwargs['stdout'] = open(log_path, 'w')
        kwargs['stderr'] = subprocess.STDOUT
    proc = subprocess.run(list(map(str, cmd)), **kwargs)
    if proc.returncode != 0:
        raise SystemExit(f'command failed with exit {proc.returncode}: {" ".join(map(str, cmd))}')


def prepare_amplicut(cfg, run_cfg, sample_sheet, out_dir, force):
    tool = cfg.get('tools', {}).get('amplicut', 'amplicut')
    ampl_cfg = cfg.get('amplicut', {})
    if run_cfg.get('amplicut_dir'):
        amp_dir = resolve_path(run_cfg['amplicut_dir'], cfg['_config_dir'])
        if not os.path.isdir(amp_dir):
            raise SystemExit(f'amplicut_dir not found: {amp_dir}')
        return amp_dir
    amp_dir = os.path.join(out_dir, 'amplicut', run_cfg['name'])
    marker = os.path.join(amp_dir, 'amplicut_run.json')
    if os.path.exists(marker) and not force:
        print(f'[skip] reuse existing amplicut output: {amp_dir}')
        return amp_dir
    if os.path.exists(amp_dir):
        if not force:
            raise SystemExit(f'amplicut output exists, refusing to overwrite: {amp_dir}')
        shutil.rmtree(amp_dir)
    os.makedirs(amp_dir, exist_ok=True)

    fastq_dir = resolve_path(run_cfg['fastq_dir'], cfg['_config_dir'])
    list_path = os.path.join(out_dir, 'work', f"{run_cfg['name']}_fastq_list.txt")
    os.makedirs(os.path.dirname(list_path), exist_ok=True)
    paths = []
    for row in sample_sheet:
        bc = row[run_cfg['name']].strip()
        fastq = os.path.join(fastq_dir, f'{bc}.fastq')
        if not os.path.exists(fastq):
            raise SystemExit(f'FASTQ not found for sample {row["sample"]} run {run_cfg["name"]}: {fastq}')
        paths.append(fastq)
    with open(list_path, 'w') as f:
        f.write('\n'.join(paths) + '\n')
    log_path = os.path.join(out_dir, 'logs', f"amplicut_{run_cfg['name']}.log")
    cmd = [tool, '-p', cfg['primer_file'], '-o', amp_dir,
           '--min-read-q', ampl_cfg.get('min_read_q', 20.0),
           '--max-edits', ampl_cfg.get('max_edits', 2),
           '--min-inner-len', ampl_cfg.get('min_inner_len', 15),
           '--min-span', ampl_cfg.get('min_span', 50),
           '--max-span', ampl_cfg.get('max_span', 800),
           '--seed-len', ampl_cfg.get('seed_len', 12),
           '--workers', ampl_cfg.get('workers', 8),
           '--batch-size', ampl_cfg.get('batch_size', 20000),
           '--progress', 'never',
           '--log-file', os.path.join(out_dir, 'logs', f"amplicut_{run_cfg['name']}.inner.log")]
    if ampl_cfg.get('trim_primer', False):
        cmd.append('--trim-primer')
    if ampl_cfg.get('keep_unmatched', False):
        cmd.append('--keep-unmatched')
    if ampl_cfg.get('no_orient', False):
        cmd.append('--no-orient')
    if run_cfg.get('split_multi', False):
        cmd.append('--split-multi')
    cmd.append(list_path)
    run_cmd(cmd, log_path)
    return amp_dir


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('config', help='pipeline JSON config')
    ap.add_argument('--force', action='store_true', help='overwrite outputs inside output_dir')
    args = ap.parse_args()

    cfg = load_config(args.config)
    base = cfg['_config_dir']
    cfg['primer_file'] = resolve_path(cfg['primer_file'], base)
    cfg['panel_error_model'] = resolve_path(cfg['panel_error_model'], base)
    cfg['panel_stats'] = resolve_path(cfg.get('panel_stats', ''), base)
    cfg['sample_sheet'] = resolve_path(cfg['sample_sheet'], base)
    cfg['output_dir'] = resolve_path(cfg['output_dir'], base)
    if cfg.get('eval_loci_tsv'):
        cfg['eval_loci_tsv'] = resolve_path(cfg['eval_loci_tsv'], base)

    out_dir = cfg['output_dir']
    if os.path.exists(out_dir) and os.listdir(out_dir) and not args.force:
        raise SystemExit(f'output_dir already exists and is non-empty: {out_dir} '
                         f'(use --force to overwrite)')
    os.makedirs(out_dir, exist_ok=True)
    work_dir = os.path.join(out_dir, 'work')
    calls_dir = os.path.join(out_dir, 'calls')
    report_dir = os.path.join(out_dir, 'report')
    os.makedirs(work_dir, exist_ok=True)
    os.makedirs(calls_dir, exist_ok=True)
    os.makedirs(report_dir, exist_ok=True)

    sample_sheet = read_sample_sheet(cfg['sample_sheet'])
    hp_cfg = cfg.get('hp_tr_finder', {})
    meas_cfg = cfg.get('measure', {})
    hp_bin = cfg.get('tools', {}).get('hp_tr_finder', 'hp_tr_finder')
    runs = cfg['runs']

    calls_paths = {}
    for run_cfg in runs:
        run = run_cfg['name']
        amp_dir = prepare_amplicut(cfg, run_cfg, sample_sheet, out_dir, args.force)

        fa = os.path.join(work_dir, f'templates_{run}.fa')
        check_absent_or_force(fa, args.force, 'template FASTA')
        run_cmd([sys.executable, os.path.join(SCRIPTS, 'templates.py'),
                 '--amplicut-dir', amp_dir, '--sample-sheet', cfg['sample_sheet'],
                 '--run', run, '--primers', cfg['primer_file'], '--out-fa', fa,
                 '--frac', cfg.get('template', {}).get('frac', 0.15),
                 '--min-count', cfg.get('template', {}).get('min_count', 5)],
                os.path.join(out_dir, 'logs', f'templates_{run}.log'))

        gff = os.path.join(work_dir, f'templates_{run}.gff')
        check_absent_or_force(gff, args.force, 'hp_tr_finder GFF')
        run_cmd([hp_bin, 'ref', fa,
                 '--unitAndRepeats', hp_cfg.get('unit_and_repeats', '2-3,3-3,4-3,5-3,6-3'),
                 '-o', gff, '--dedupNested'],
                os.path.join(out_dir, 'logs', f'hp_tr_finder_{run}.log'))

        measure_pkl = os.path.join(work_dir, f'measure_{run}.pkl')
        check_absent_or_force(measure_pkl, args.force, 'measurement pickle')
        run_cmd([sys.executable, os.path.join(SCRIPTS, 'measure.py'),
                 '--amplicut-dir', amp_dir, '--sample-sheet', cfg['sample_sheet'],
                 '--run', run, '--primers', cfg['primer_file'],
                 '--gff', gff, '--fa', fa, '--out', measure_pkl,
                 '--min-ssr-len', meas_cfg.get('min_ssr_len', 6),
                 '--merge-gap', meas_cfg.get('merge_gap', 12),
                 '--anchor-len', meas_cfg.get('anchor_len', 24),
                 '--min-anchor', meas_cfg.get('min_anchor', 8),
                 '--pad', meas_cfg.get('pad', 6),
                 '--procs', meas_cfg.get('procs', 1)],
                os.path.join(out_dir, 'logs', f'measure_{run}.log'))

        calls = os.path.join(calls_dir, f'calls_{run}.tsv')
        check_absent_or_force(calls, args.force, 'calls TSV')
        run_cmd([sys.executable, os.path.join(SCRIPTS, 'genotype.py'),
                 '--measure', measure_pkl,
                 '--panel-error-model', cfg['panel_error_model'],
                 '--panel-stats', cfg.get('panel_stats', ''),
                 '--out', calls],
                os.path.join(out_dir, 'logs', f'genotype_{run}.log'))
        calls_paths[run] = calls

    if len(runs) >= 2:
        run1, run2 = runs[0]['name'], runs[1]['name']
        cmd = [sys.executable, os.path.join(SCRIPTS, 'compare.py'),
               '--calls1', calls_paths[run1], '--calls2', calls_paths[run2],
               '--out-dir', report_dir, '--run1', run1, '--run2', run2]
        if cfg.get('eval_loci_tsv'):
            cmd += ['--loci', cfg['eval_loci_tsv']]
        run_cmd(cmd, os.path.join(out_dir, 'logs', 'compare.log'))

    meta = {
        'pipeline': 'ssr_region_ml',
        'strategy': 'combined_best_ssr_region',
        'config': os.path.abspath(args.config),
        'runs': [r['name'] for r in runs],
        'fixed_parameters': {
            'template': {'frac': cfg.get('template', {}).get('frac', 0.15),
                         'min_count': cfg.get('template', {}).get('min_count', 5)},
            'hp_tr_finder': hp_cfg,
            'measure': meas_cfg,
            'kernel': {'sigma': 2.5, 'temper': 0.8, 'floor': 1e-4},
            'decision': {
                'lr_thresh': 30.0, 'dlln_thresh': 0.5, 'dlln_adj': 0.4,
                'min_minor': 0.15, 'adj_minor': 0.40, 'min_minor_reads': 10,
                'grid': 'auto', 'auto_grid_frac': 0.75,
                'cand_mode': 'support', 'cand_min_frac': 0.05,
                'phase_conf': 5.0, 'em_iter': 25,
            },
        },
        'outputs': {'calls': calls_paths, 'report_dir': report_dir},
    }
    with open(os.path.join(out_dir, 'pipeline_meta.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    print('[done]', out_dir)


if __name__ == '__main__':
    main()

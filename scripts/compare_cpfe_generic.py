#!/usr/bin/env python3
"""Generic Abaqus vs MOOSE CPFEM CSV comparison (single / bi / polycrystal).

Uses CSV exports, NOT Abaqus ODBs or MOOSE Exodus directly. Plot files, an
aligned table and numerical errors are produced for each named case.

Examples
--------
  python compare_cpfe_generic.py --abaqus single_abaqus.csv --moose single_moose.csv
  python compare_cpfe_generic.py --case single a1.csv m1.csv \\
      --case poly a_poly.csv m_poly.csv --kind poly polycrystal --format both
  python compare_cpfe_generic.py --case bi a_bi_macro.csv m_bi_macro.csv \\
      --kind bi bicrystal --grain-case bi a_bi_grains.csv m_bi_grains.csv

Multigrain input: either macroscopic histories (one row/time) or LONG-FORM
integration-point/grain rows with ``grain_id``, ``time``, and ``IVOL`` or
``volume`` (also a global strain repeated consistently at each time if plotting
against strain). Volume averaging is performed before solver comparison.
For per-grain comparisons use --grain-case, or supply grain_id within --case
files; a grain-ID mapping can be provided with --grain-map.

The preset 'marin' slip-system remapping applies ONLY to the specific twelve
FCC slip systems provided in the user's Marin test. Default is identity.
No cross-grain averages of signed slip rates are interpreted as slip activity:
multigrain total |slip-rate| uses local rates BEFORE volume averaging.

Requires Python 3, NumPy, matplotlib. Plot backend is noninteractive.
"""
from __future__ import annotations
import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ABAQUS zero-based system i -> MOOSE zero-based system j.
MARIN_MAP = (0, 1, 2, 3, 4, 5, 10, 9, 11, 7, 6, 8)
MARIN_SIGNS = (1, -1, 1, -1, -1, 1, 1, 1, 1, -1, -1, 1)
ALIASES = {
    'time': ('time', 'step_time', 'total_time'),
    'strain': ('true_compressive_strain', 'macro_true_compressive_strain',
               'global_true_compressive_strain', 'global_strain', 'strain',
               'strain_zz', 'eps_zz', 'le33', 'epsilon_zz'),
    'stress': ('true_compressive_stress', 'compressive_stress', 'stress',
               'stress_zz', 'sigma_zz', 's33', 'sigma33'),
    'grain': ('grain_id', 'grain', 'grainid', 'grain_label'),
    'weight': ('ivol', 'ip_volume', 'integration_point_volume', 'volume', 'weight'),
}
STRESS_NEGATE = {'stress_zz', 'sigma_zz', 's33', 'sigma33'}
SIGNED_STRAIN = {'strain_zz', 'eps_zz', 'le33', 'epsilon_zz'}


def safe_name(value):
    return re.sub(r'[^a-zA-Z0-9_.-]+', '_', str(value)).strip('_') or 'case'


def identify(keys, canonical, override=None):
    lookup = {k.lower().strip(): k for k in keys}
    candidates = (override,) if override else ALIASES[canonical]
    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]
    return None


@dataclass
class InputData:
    path: Path
    cols: dict[str, np.ndarray]
    grains: np.ndarray | None
    weight_name: str | None


def load_csv(path: Path, args) -> InputData:
    if not path.is_file():
        raise FileNotFoundError('CSV does not exist: ' + str(path))
    with path.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError('CSV missing a header: ' + str(path))
        headers = [k.strip() for k in reader.fieldnames]
        rows = list(reader)
    if len(rows) < 2:
        raise ValueError('CSV requires at least 2 rows: ' + str(path))
    numeric = {}
    for field in reader.fieldnames:
        try:
            numeric[field.strip()] = np.array([
                float(r[field]) if r[field].strip() else np.nan for r in rows
            ], dtype=float)
        except (TypeError, ValueError):
            pass
    gkey = identify(headers, 'grain', args.grain_col)
    grain_ids = np.array([r[gkey].strip() for r in rows], dtype=str) if gkey else None
    wkey = identify(headers, 'weight', args.weight_col)
    if wkey and wkey not in numeric:
        raise ValueError('Volume/weight column must be numeric: ' + wkey)
    return InputData(path, numeric, grain_ids, wkey)


def standardized(source: InputData, args) -> dict[str, np.ndarray]:
    data = dict(source.cols)
    tcol = identify(data.keys(), 'time', args.time_col)
    scol = identify(data.keys(), 'stress', args.stress_col)
    ecol = identify(data.keys(), 'strain', args.strain_col)
    if tcol:
        data['_time'] = np.asarray(data[tcol], dtype=float)
    if scol:
        vals = np.asarray(data[scol], dtype=float)
        data['_stress'] = -vals if (scol.lower() in STRESS_NEGATE and not args.stress_as_is) else vals
    if ecol:
        vals = np.asarray(data[ecol], dtype=float)
        data['_strain'] = -vals if (ecol.lower() in SIGNED_STRAIN and not args.strain_as_is) else vals
    elif args.height is not None:
        # Usable only when absolute prescribed top-face displacement is exported.
        ukey = next((k for k in ('disp_z', 'u3', 'U3') if k in data), None)
        if ukey:
            stretch = 1.0 + data[ukey] / args.height
            if np.any(stretch <= 0):
                raise ValueError('Nonpositive height stretch in ' + str(source.path))
            data['_strain'] = -np.log(stretch)
    # Recover scalar Voce resistance if per-system fields exist.
    gss_names = find_series(data, ('gss_', 'slip_resistance_'))
    if gss_names:
        data['_gss_mean'] = np.nanmean(np.column_stack([data[k] for _, k in gss_names]), axis=1)
    rates = find_series(data, ('slip_rate_', 'gamma_dot_'))
    if rates:
        # IMPORTANT: before volume averaging when called on local grain/IP rows.
        data['_local_total_abs_slip'] = np.nansum(
            np.abs(np.column_stack([data[k] for _, k in rates])), axis=1)
    return data


def find_series(columns, prefixes):
    result = {}
    for key in columns:
        for prefix in prefixes:
            m = re.fullmatch(re.escape(prefix) + r'(\d+)', key.lower())
            if m:
                result[int(m.group(1))] = key
                break
    return sorted(result.items())


def make_history(src: InputData, args, *, aggregate=True):
    data = standardized(src, args)
    if '_time' not in data:
        raise ValueError(f'Missing time column in {src.path}')
    if '_stress' not in data:
        raise ValueError(f'Missing stress column in {src.path}')
    if src.grains is None or not aggregate:
        order = np.argsort(data['_time'], kind='stable')
        return {k: v[order] for k, v in data.items()}

    # Long-form grain/IP data; sum numerators by common time, using IVOL.
    if src.weight_name is None and not args.assume_equal_volume:
        raise ValueError(
            f'{src.path}: grain_id detected but no IVOL/volume column. '
            'Provide volume weights or explicitly use --assume-equal-volume.'
        )
    w = data[src.weight_name] if src.weight_name else np.ones(len(data['_time']))
    if not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError(f'{src.path}: invalid integration-point weights')
    times, inv = np.unique(data['_time'], return_inverse=True)
    n = len(times)
    history: dict[str, np.ndarray] = {'_time': times}
    # Grouped volume means computed in O(rows * fields), not a full rescan
    # of all rows for every output time. This matters for polycrystal CSVs.
    for key, v in data.items():
        if key == '_time' or key == src.weight_name:
            continue
        finite = np.isfinite(v)
        sumw = np.bincount(inv[finite], weights=w[finite], minlength=n)
        weighted = np.bincount(inv[finite], weights=w[finite] * v[finite], minlength=n)
        arr = np.full(n, np.nan, dtype=float)
        np.divide(weighted, sumw, out=arr, where=sumw > 0)
        if key == '_strain' and np.any(finite):
            # Check that exported axial strain is GLOBAL (equal among all grains
            # at any given time). Local grain strains cannot stand in for it.
            low = np.full(n, np.inf)
            high = np.full(n, -np.inf)
            np.minimum.at(low, inv[finite], v[finite])
            np.maximum.at(high, inv[finite], v[finite])
            arr[high - low > 1.0e-5] = np.nan
        history[key] = arr
    return history


def group_grain_histories(src: InputData, args):
    if src.grains is None:
        return {}
    data = standardized(src, args)
    if '_time' not in data or '_stress' not in data:
        return {}
    if src.weight_name:
        weights = data[src.weight_name]
    else:
        if not args.assume_equal_volume:
            print(f'WARNING: {src.path}: grain data without IVOL; grain means will '
                  'use equal row weights (not verified volume averages).', file=sys.stderr)
        weights = np.ones(len(data['_time']))
    out = {}
    for gid in np.unique(src.grains):
        selected = src.grains == gid
        times, inv = np.unique(data['_time'][selected], return_inverse=True)
        ww = weights[selected]
        hist = {'_time': times}
        for key in ('_stress', '_gss_mean', '_local_total_abs_slip'):
            if key not in data:
                continue
            vals = data[key][selected]
            finite = np.isfinite(vals) & np.isfinite(ww) & (ww > 0)
            sw = np.bincount(inv[finite], weights=ww[finite], minlength=len(times))
            sy = np.bincount(inv[finite], weights=ww[finite]*vals[finite], minlength=len(times))
            result = np.full(len(times), np.nan)
            np.divide(sy, sw, out=result, where=sw > 0)
            hist[key] = result
        out[str(gid)] = hist
    return out


def xy_unique(x, y):
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    if len(x) < 2:
        raise ValueError('Need >= 2 valid data points')
    order = np.argsort(x, kind='stable')
    x, y = x[order], y[order]
    keep = np.r_[x[1:] != x[:-1], True]
    return x[keep], y[keep]


def align(a, b, field, xfield, npoints):
    ax, ay = xy_unique(a[xfield], a[field])
    bx, by = xy_unique(b[xfield], b[field])
    low, high = max(ax[0], bx[0]), min(ax[-1], bx[-1])
    if high <= low:
        raise ValueError(f'No common {xfield} range for {field}: '
                         f'Abaqus [{ax[0]:g}, {ax[-1]:g}], MOOSE [{bx[0]:g}, {bx[-1]:g}]')
    xx = np.linspace(low, high, npoints)
    return xx, np.interp(xx, ax, ay), np.interp(xx, bx, by)


def error_metrics(a, b):
    diff = b - a
    scale = np.max(np.abs(a))
    rmse = float(np.sqrt(np.mean(diff ** 2)))
    return {
        'rmse': rmse,
        'nrmse_percent_of_abaqus_peak': 100 * rmse / scale if scale > 1e-14 else float('nan'),
        'max_absolute_difference': float(np.max(np.abs(diff))),
        'final_abaqus': float(a[-1]),
        'final_moose': float(b[-1]),
        'final_moose_minus_abaqus': float(diff[-1]),
        'final_relative_percent': 100 * diff[-1] / abs(a[-1]) if abs(a[-1]) > 1e-14 else float('nan'),
    }


def save_table(path, cols):
    keys = list(cols)
    n = len(next(iter(cols.values())))
    with path.open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(keys)
        for i in range(n):
            writer.writerow([float(cols[k][i]) for k in keys])


def save_rows(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def axes_style(ax, xlabel, ylabel, title):
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    ax.grid(alpha=0.19)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


def save_fig(fig, folder, stem, args):
    fig.tight_layout()
    formats = ('png', 'pdf') if args.format == 'both' else (args.format,)
    for ext in formats:
        fig.savefig(folder / f'{stem}.{ext}', dpi=args.dpi, bbox_inches='tight')
    plt.close(fig)


def plot_pair(folder, stem, x, av, mv, xlabel, ylabel, title, args):
    fig, ax = plt.subplots(figsize=(8.0, 5.2))
    ax.plot(x, av, linewidth=2.1, label='Abaqus')
    ax.plot(x, mv, linewidth=2, linestyle='--', label='MOOSE')
    axes_style(ax, xlabel, ylabel, title)
    ax.legend(frameon=False)
    save_fig(fig, folder, stem, args)


def plot_error(folder, stem, x, av, mv, xlabel, ylabel, title, args):
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    ax.plot(x, mv-av, lw=1.8)
    ax.axhline(0, color='0.4', ls=':', linewidth=1)
    axes_style(ax, xlabel, ylabel, title)
    save_fig(fig, folder, stem, args)


def rate_columns(hist):
    return dict(find_series(hist, ('slip_rate_', 'gamma_dot_')))


def rate_pairs(ahist, mhist, kind, args):
    ac, mc = rate_columns(ahist), rate_columns(mhist)
    if not ac or not mc:
        return []
    if kind != 'single':
        return []  # signed averages over grains are NOT valid activity comparisons
    result = []
    for ai, acol in ac.items():
        mi = MARIN_MAP[ai] if args.slip_map == 'marin' and ai < len(MARIN_MAP) else ai
        factor = MARIN_SIGNS[ai] if args.slip_map == 'marin' and ai < len(MARIN_SIGNS) else 1
        if mi in mc:
            result.append((ai, mi, factor, acol, mc[mi]))
    return result


def plot_rates(folder, ahist, mhist, kind, xfield, xlabel, args):
    pairs = rate_pairs(ahist, mhist, kind, args)
    if not pairs:
        return
    ranked = []
    for ai, mi, factor, acol, mcol in pairs:
        # Use the same temporary comparison field in both histories so the
        # correct mapped indices and sign conventions are always compared.
        a_copy, b_copy = dict(ahist), dict(mhist)
        a_copy['_mapped_rate'] = factor * ahist[acol]
        b_copy['_mapped_rate'] = mhist[mcol]
        x, av, mv = align(a_copy, b_copy, '_mapped_rate', xfield, args.npoints)
        ranked.append((np.max(np.abs(av)) + np.max(np.abs(mv)), ai, mi, x, av, mv))
    ranked.sort(reverse=True)
    top = ranked[:min(args.top_slip, len(ranked))]
    fig, axs = plt.subplots(len(top), 1, figsize=(8, max(3, 2.7 * len(top))), sharex=True)
    axs = np.atleast_1d(axs)
    for ax, (_, ai, mi, x, av, mv) in zip(axs, top):
        ax.plot(x, av, label=f'Abaqus s{ai+1} (sign mapped)', lw=1.6)
        ax.plot(x, mv, '--', label=f'MOOSE s{mi+1}', lw=1.6)
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=8)
        ax.set_ylabel('Slip rate (1/s)')
    axs[-1].set_xlabel(xlabel)
    fig.suptitle('Dominant mapped signed slip rates (single crystal only)')
    save_fig(fig, folder, '05_dominant_slip_rates', args)
    if len(ranked) == 12:
        fig, axs = plt.subplots(4, 3, figsize=(13, 11), sharex=True)
        for ax, (_, ai, mi, x, av, mv) in zip(axs.flat, sorted(ranked, key=lambda p: p[1])):
            ax.plot(x, av, lw=1.2)
            ax.plot(x, mv, '--', lw=1.2)
            ax.set_title(f'Abaqus s{ai+1} ↔ MOOSE s{mi+1}', fontsize=10)
            ax.grid(alpha=.2)
        for ax in axs[-1]:
            ax.set_xlabel(xlabel)
        for ax in axs[:, 0]:
            ax.set_ylabel('Slip rate (1/s)')
        fig.suptitle('All 12 FCC slip-rate comparisons (solid: Abaqus; dashed: MOOSE)')
        save_fig(fig, folder, '06_all_slip_rates', args)


def match_grains(a, m, mapping):
    if mapping:
        return [(x, y) for x, y in mapping if x in a and y in m]
    return [(g, g) for g in sorted(a) if g in m]


def load_grain_map(path):
    with path.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if len(fields) < 2:
            raise ValueError('Grain map needs >=2 columns: abaqus_grain,moose_grain')
        a = next((c for c in fields if c.lower() == 'abaqus_grain'), fields[0])
        m = next((c for c in fields if c.lower() == 'moose_grain'), fields[1])
        return [(row[a].strip(), row[m].strip()) for row in reader]


def plot_grains(folder, ag, mg, pairs, args):
    if not pairs:
        return []
    rows = []
    # Use TIME for grain histories: locally resolved strain may differ by grain.
    top = pairs[:args.max_grains]
    for field, stem, ylabel, heading in (
        ('_stress', '07_grain_stress', f'Compressive stress ({args.stress_unit})',
         'Grain-wise compressive stress'),
        ('_gss_mean', '08_grain_gss', f'Mean slip resistance ({args.stress_unit})',
         'Grain-wise mean slip resistance'),
        ('_local_total_abs_slip', '09_grain_slip_activity', 'Sum |slip rates| (1/s)',
         'Grain-wise slip activity'),
    ):
        if not any(field in ag[ga] and field in mg[gm] for ga, gm in top):
            continue
        fig, axs = plt.subplots(len(top), 1, figsize=(8.5, 2.8 * len(top)), sharex=True)
        axs = np.atleast_1d(axs)
        for ax, (ga, gm) in zip(axs, top):
            a, m = ag[ga], mg[gm]
            if field not in a or field not in m:
                ax.set_axis_off()
                continue
            try:
                x, av, mv = align(a, m, field, '_time', args.npoints)
            except ValueError as exc:
                print('WARNING: skipping grain pair', ga, gm, exc, file=sys.stderr)
                ax.set_axis_off()
                continue
            ax.plot(x, av, lw=1.6, label='Abaqus')
            ax.plot(x, mv, '--', lw=1.6, label='MOOSE')
            ax.set_ylabel(ylabel)
            ax.set_title(f'Grain Abaqus {ga} ↔ MOOSE {gm}', fontsize=10)
            ax.grid(alpha=.2)
            ax.legend(frameon=False, fontsize=8)
        axs[-1].set_xlabel('Time (s)')
        fig.suptitle(heading, y=1.01)
        save_fig(fig, folder, stem, args)
    for ga, gm in pairs:
        a, m = ag[ga], mg[gm]
        for f, metric in (('_stress', 'grain_stress'),
                          ('_gss_mean', 'grain_mean_gss'),
                          ('_local_total_abs_slip', 'grain_total_abs_slip_rate')):
            if f in a and f in m:
                try:
                    _, av, mv = align(a, m, f, '_time', args.npoints)
                except ValueError:
                    continue
                rows.append({'abaqus_grain': ga, 'moose_grain': gm,
                             'quantity': metric, **error_metrics(av, mv)})
    return rows


def run_case(name, abaqus_path, moose_path, args, kind, grains_spec=None, grain_map=None):
    a_src, m_src = load_csv(abaqus_path, args), load_csv(moose_path, args)
    a, m = make_history(a_src, args), make_history(m_src, args)
    if kind == 'auto':
        n = max(len(np.unique(s.grains)) if s.grains is not None else 0
                for s in (a_src, m_src))
        kind = 'single' if n <= 1 else 'bicrystal' if n == 2 else 'polycrystal'
        if n == 0:
            print(f'NOTE: {name}: no grain_id columns. Assuming single crystal. '
                  'For a polycrystal macroscopic CSV specify --kind '
                  f'{name} polycrystal to disable misleading signed-rate averages.')
    folder = args.outdir / safe_name(name)
    folder.mkdir(parents=True, exist_ok=True)
    xfield = '_strain' if args.x == 'strain' else '_time'
    xlabel = 'True compressive strain' if args.x == 'strain' else 'Time (s)'
    if xfield not in a or xfield not in m or not np.any(np.isfinite(a[xfield])) or not np.any(np.isfinite(m[xfield])):
        raise ValueError(f'{name}: missing global {args.x}. '
                         'For long-form polycrystal CSV, supply a common global strain at each time, '
                         'or run with --x time / use macroscopic history CSV.')

    # Compare globally at common x. Each case is independent.
    table = {args.x: None}
    metrics = []
    series_to_compare = [('_stress', 'stress', 'Macroscopic compressive stress',
                          f'Stress ({args.stress_unit})'),
                         ('_gss_mean', 'gss_mean', 'Mean slip-system resistance',
                          f'Resistance ({args.stress_unit})')]
    for extra in args.extra_field:
        series_to_compare.append((extra, safe_name(extra), extra, extra))
    for field, output, title, unit in series_to_compare:
        if field not in a or field not in m:
            if field == '_stress':
                raise ValueError('Stress not found in both CSVs')
            print(f'INFO {name}: skipping {output}: not in both CSVs')
            continue
        x, av, mv = align(a, m, field, xfield, args.npoints)
        table[args.x] = x
        table[f'{output}_abaqus'] = av
        table[f'{output}_moose'] = mv
        table[f'{output}_difference'] = mv - av
        metrics.append({'case': name, 'case_type': kind, 'quantity': output,
                        **error_metrics(av, mv)})
        stem = '01_stress' if field == '_stress' else '03_gss' if field == '_gss_mean' else f'extra_{output}'
        plot_pair(folder, stem, x, av, mv, xlabel, unit, title, args)
        if field == '_stress':
            plot_error(folder, '02_stress_error', x, av, mv, xlabel,
                       f'MOOSE − Abaqus ({args.stress_unit})', 'Macroscopic stress difference', args)
        elif field == '_gss_mean':
            plot_error(folder, '04_gss_error', x, av, mv, xlabel,
                       f'MOOSE − Abaqus ({args.stress_unit})', 'Mean resistance difference', args)

    # Only valid for single crystals OR raw local/grain data. In polycrystal
    # macroscopic-only CSVs sum(|average rate|) hides cancellation.
    if kind == 'single':
        if '_local_total_abs_slip' in a and '_local_total_abs_slip' in m:
            x, av, mv = align(a, m, '_local_total_abs_slip', xfield, args.npoints)
            plot_pair(folder, '05_total_abs_slip_rate', x, av, mv, xlabel,
                      'Sum |slip rates| (1/s)', 'Total slip activity', args)
            metrics.append({'case': name, 'case_type': kind, 'quantity': 'total_abs_slip_rate',
                            **error_metrics(av, mv)})
        plot_rates(folder, a, m, kind, xfield, xlabel, args)
    else:
        # The raw grouped data, if supplied, preserves the sum of absolute
        # slip rates BEFORE averaging over grains or integration points.
        if a_src.grains is not None and m_src.grains is not None and \
           '_local_total_abs_slip' in a and '_local_total_abs_slip' in m:
            x, av, mv = align(a, m, '_local_total_abs_slip', xfield, args.npoints)
            plot_pair(folder, '05_total_abs_slip_rate', x, av, mv, xlabel,
                      'Volume-mean sum |slip rates| (1/s)', 'Aggregate slip activity', args)
            metrics.append({'case': name, 'case_type': kind, 'quantity': 'volume_mean_total_abs_slip',
                            **error_metrics(av, mv)})
        else:
            print(f'INFO {name}: no aggregate slip-rate plot from macroscopic rates. '
                  'Supply grain/IP-rate CSVs for physical total slip activity.')

    ga_src, gm_src = (a_src, m_src)
    if grains_spec:
        ga_src = load_csv(grains_spec[0], args)
        gm_src = load_csv(grains_spec[1], args)
    if ga_src.grains is not None and gm_src.grains is not None:
        ag, mg = group_grain_histories(ga_src, args), group_grain_histories(gm_src, args)
        pairs = match_grains(ag, mg, grain_map)
        print(f'Case {name}: matched {len(pairs)} grain(s) of {len(ag)} Abaqus / {len(mg)} MOOSE.')
        if not pairs:
            print(f'WARNING: {name}: no grain IDs matched; provide --grain-map.', file=sys.stderr)
        else:
            gmetrics = plot_grains(folder, ag, mg, pairs, args)
            save_rows(folder / 'grain_metrics.csv', gmetrics)
    save_table(folder / 'aligned_results.csv', table)
    save_rows(folder / 'metrics.csv', metrics)
    print(f'Case {name} ({kind}): comparison saved to {folder}')
    for row in metrics:
        print(f"  {row['quantity']}: RMSE={row['rmse']:.6g}, "
              f"normalized={row['nrmse_percent_of_abaqus_peak']:.4g}%, "
              f"final difference={row['final_relative_percent']:.4g}%")
    return metrics, table


def overview(results, args):
    if len(results) < 2:
        return
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    for name, table in results:
        x = table[args.x]
        ax.plot(x, table['stress_abaqus'], label=f'{name}: Abaqus', lw=1.9)
        ax.plot(x, table['stress_moose'], '--', label=f'{name}: MOOSE', lw=1.9)
    axes_style(ax, 'True compressive strain' if args.x == 'strain' else 'Time (s)',
               f'Compressive stress ({args.stress_unit})', 'Cross-case stress comparison')
    ax.legend(frameon=False, fontsize=8, ncol=2)
    save_fig(fig, args.outdir, 'overview_all_cases_stress', args)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--abaqus', type=Path, help='Abaqus CSV for one comparison')
    p.add_argument('--moose', type=Path, help='MOOSE CSV for one comparison')
    p.add_argument('--name', default='case', help='Name when using --abaqus/--moose')
    p.add_argument('--case', dest='cases', nargs=3, action='append', metavar=('NAME','ABAQUS_CSV','MOOSE_CSV'),
                   help='Named comparison case; repeat for several cases in one command')
    p.add_argument('--kind', nargs=2, action='append', metavar=('NAME','TYPE'),
                   help='Set TYPE=single|bicrystal|polycrystal (auto otherwise); use for macro-only poly CSVs')
    p.add_argument('--grain-case', nargs=3, action='append', metavar=('NAME','ABAQUS_GRAINS','MOOSE_GRAINS'),
                   help='Optional long-form grain/IP CSV pair for named case')
    p.add_argument('--grain-map', nargs=2, action='append', metavar=('NAME','MAP_CSV'),
                   help='Optional per-case CSV mapping abaqus_grain,moose_grain')
    p.add_argument('--outdir', type=Path, default=Path('cpfe_comparison'))
    p.add_argument('--format', choices=['png','pdf','both'], default='png')
    p.add_argument('--dpi', type=int, default=200)
    p.add_argument('--npoints', type=int, default=501)
    p.add_argument('--x', choices=['strain','time'], default='strain')
    p.add_argument('--slip-map', choices=['identity','marin'], default='identity',
                   help='Marin mapping ONLY for supplied FCC slip-list pair')
    p.add_argument('--top-slip', type=int, default=4)
    p.add_argument('--max-grains', type=int, default=8,
                   help='Maximum grains drawn (metrics are saved for ALL matched grains)')
    p.add_argument('--stress-unit', default='MPa')
    p.add_argument('--strain-col', help='Override true compressive strain column (same name in both CSVs)')
    p.add_argument('--time-col', help='Override time column')
    p.add_argument('--stress-col', help='Override stress column')
    p.add_argument('--grain-col', help='Override grain ID column')
    p.add_argument('--weight-col', help='Override IP/grain volume column')
    p.add_argument('--stress-as-is', action='store_true', help='Do not negate raw S33/stress_zz')
    p.add_argument('--strain-as-is', action='store_true', help='Do not negate raw LE33/strain_zz')
    p.add_argument('--height', type=float, help='Initial height: compute strain from disp_z if no strain column')
    p.add_argument('--assume-equal-volume', action='store_true',
                   help='Permit unweighted aggregation of long-form grain/IP data (use with caution)')
    p.add_argument('--extra-field', action='append', default=[],
                   help='Optional identically named scalar CSV column, can repeat')
    args = p.parse_args()
    if bool(args.abaqus) != bool(args.moose):
        p.error('--abaqus and --moose must be specified together')
    if not args.cases and not args.abaqus:
        p.error('Provide --abaqus A.csv --moose M.csv, or at least one --case NAME A.csv M.csv')
    if args.npoints < 10 or args.top_slip < 1 or args.max_grains < 1 or args.dpi < 50:
        p.error('npoints>=10, top-slip>=1, max-grains>=1, dpi>=50 required')
    if args.height is not None and args.height <= 0:
        p.error('--height must be positive')
    return args


def main():
    args = parse_args()
    cases = [(n, Path(a), Path(m)) for n,a,m in (args.cases or [])]
    if args.abaqus:
        cases.insert(0, (args.name, args.abaqus, args.moose))
    names = [c[0] for c in cases]
    if len(names) != len(set(names)):
        raise ValueError('Case names must be unique')
    kinds = dict(args.kind or [])
    grain_specs = {n: (Path(a), Path(m)) for n,a,m in (args.grain_case or [])}
    grain_maps = {n: load_grain_map(Path(f)) for n, f in (args.grain_map or [])}
    if set(kinds) - set(names) or set(grain_specs) - set(names) or set(grain_maps) - set(names):
        raise ValueError('--kind/--grain-case/--grain-map must use an existing case NAME')
    if any(v not in ('auto', 'single','bicrystal','polycrystal') for v in kinds.values()):
        raise ValueError('--kind TYPE must be single|bicrystal|polycrystal|auto')
    args.outdir.mkdir(parents=True, exist_ok=True)
    all_rows, all_curves = [], []
    for name, ap, mp in cases:
        metric_rows, table = run_case(name, ap, mp, args, kinds.get(name, 'auto'),
                                      grain_specs.get(name), grain_maps.get(name))
        all_rows.extend(metric_rows)
        all_curves.append((name, table))
    save_rows(args.outdir / 'overview_metrics.csv', all_rows)
    overview(all_curves, args)
    print(f'Finished {len(cases)} comparison case(s). Root output: {args.outdir}')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, KeyError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(2)

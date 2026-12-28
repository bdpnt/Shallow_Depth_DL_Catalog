"""
ign_ldg_full_comparison.py
============================
Report figure: depth maps of two source bulletins plus three histograms comparing them.

Five panels drawn in one PyGMT run, at their printed width (16 cm = `\\linewidth`):

* (a), (b) — the two bulletins side by side (IGN left, LDG right by default),
  every event coloured by depth and sized by magnitude, drawn exactly as
  `source_depth_maps.py` does (same reader, symbol law, colour map, relief);
* (c) — depth distribution of both bulletins, same 0.5 km bins, as step outlines;
* (d) — depth difference (left - right) and (e) epicentral distance between the
  two solutions of the earthquakes reported by both agencies. Events are paired
  with the time and distance limits of the fusion's strict test (2 s, 15 km),
  one-to-one, closest in time first. The fusion's magnitude limit is not applied.

Only events inside the map region enter panels (c)-(e). Values outside the
histogram ranges are left out (not piled into the last bin) and counted in the
returned dict. Read-only: the bulletins are only read.

Usage
-----
    /opt/miniconda3/envs/pygmt_env/bin/python complem_figures/ign_ldg_full_comparison.py \\
        --left   obs/IGN_20-25.obs \\
        --right  obs/LDG_20-25.obs \\
        --output complem_figures/ign_ldg_full_comparison/IGN_LDG_full.png

    # Minimal / all defaults
    /opt/miniconda3/envs/pygmt_env/bin/python complem_figures/ign_ldg_full_comparison.py
"""

import argparse
import os
import sys
from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import pandas as pd
import pygmt as pg

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
try:
    from complem_figures.basemap_lines import (ABOVE_SEA_COLOR, PYGMT_SHORELINE,
                                               draw_relief_pygmt)
    from complem_figures.source_depth_maps import (DEFAULT_REGION, _ORIG_MAP_WIDTH,
                                                   _open_text, _sizes, read_bulletin)
except ImportError:                                     # run as a script
    from basemap_lines import ABOVE_SEA_COLOR, PYGMT_SHORELINE, draw_relief_pygmt
    from source_depth_maps import (DEFAULT_REGION, _ORIG_MAP_WIDTH,
                                   _open_text, _sizes, read_bulletin)

# ---------------------------------------------------------------------------
# Module paths
# ---------------------------------------------------------------------------

_MODULE_DIR   = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.dirname(_MODULE_DIR)

_DEFAULT_LEFT   = os.path.join(_PROJECT_ROOT, 'obs', 'IGN_20-25.obs')
_DEFAULT_RIGHT  = os.path.join(_PROJECT_ROOT, 'obs', 'LDG_20-25.obs')
_DEFAULT_OUTPUT = os.path.join(_MODULE_DIR, 'ign_ldg_full_comparison', 'IGN_LDG_full.png')

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Pairing: time and distance limits of the fusion's strict test, without its
# magnitude limit (global_obs/fuse_bulletins.py)
PAIR_DT_MAX = 2.0           # s
PAIR_DX_MAX = 15.0          # km

COLOR_LEFT  = '37/125/224'  # #257de0 — panel (c), left bulletin
COLOR_RIGHT = '244/114/48'  # #f47230 — panel (c), right bulletin
COLOR_PAIR  = '91/103/112'  # #5b6770 — neutral: (d)/(e) belong to neither agency
GRID_PEN    = '0.25p,215/215/215'
REF_PEN     = '0.6p,60/60/60,-'


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class IgnLdgFullComparisonParams:
    left:         str = _DEFAULT_LEFT
    right:        str = _DEFAULT_RIGHT
    figSave:      str = _DEFAULT_OUTPUT
    left_name:    str = 'IGN'
    right_name:   str = 'LDG'
    map_region:   Optional[list] = None
    width_cm:     float = 16.0
    map_gap_cm:   float = 0.35
    hist_h_cm:    float = 3.4
    hist_w_cm:    list  = field(default_factory=lambda: [4.3, 3.85, 3.85])
    hist_gap_cm:  float = 1.3
    hist_dx_cm:   float = 0.4      # extra left shift of panel (c), room for its y label
    hist_dy_cm:   float = -5.8     # bottom of panels (c)-(e), from the maps' bottom
    depth_range:  list  = field(default_factory=lambda: [-3.0, 30.0, 0.5])
    dz_range:     list  = field(default_factory=lambda: [-15.0, 15.0, 1.0])
    dx_range:     list  = field(default_factory=lambda: [0.0, 15.0, 0.5])
    max_depth:    float = 15.0
    convert_mags: bool  = True
    dem:          bool  = True
    font_annot:   str   = '8p'
    font_label:   str   = '8p'
    font_legend:  str   = '7p'
    font_tag:     str   = '11p'


# ---------------------------------------------------------------------------
# Internal helpers — data
# ---------------------------------------------------------------------------

def _read_events(path, region):
    """Event lines of a .obs -> DataFrame(time, lat, lon, depth) inside region [W, E, S, N]."""
    rows = []
    handle, _ = _open_text(path)
    with handle:
        for line in handle:
            if not line.startswith('# '):
                continue
            t = line[2:].split()
            try:
                rows.append((int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4]),
                             float(t[5]), float(t[6]), float(t[7]), float(t[8])))
            except (ValueError, IndexError):
                pass
    df = pd.DataFrame(rows, columns=['y', 'mo', 'd', 'h', 'mi', 's', 'lat', 'lon', 'depth'])
    df['time'] = (pd.to_datetime(dict(year=df.y, month=df.mo, day=df.d, hour=df.h, minute=df.mi))
                  + pd.to_timedelta(df.s, unit='s'))
    w, e, s, n = region
    keep = df.lon.between(w, e) & df.lat.between(s, n)
    return df.loc[keep, ['time', 'lat', 'lon', 'depth']].sort_values('time').reset_index(drop=True)


def _epicentral_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = (np.sin((p2 - p1) / 2) ** 2
         + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2)
    return 2 * 6371.0 * np.arcsin(np.sqrt(a))


def _seconds(times):
    """Seconds since epoch, whatever the pandas datetime resolution (ns, us or s)."""
    return times.to_numpy().astype('datetime64[ms]').astype('int64') / 1e3


def _pair_events(left, right):
    """One-to-one pairs within PAIR_DT_MAX s and PAIR_DX_MAX km, closest in time first."""
    tl, tr = _seconds(left.time), _seconds(right.time)
    lat_r, lon_r = right.lat.to_numpy(), right.lon.to_numpy()
    candidates = []
    for i in range(len(left)):
        lo = np.searchsorted(tr, tl[i] - PAIR_DT_MAX)
        hi = np.searchsorted(tr, tl[i] + PAIR_DT_MAX, side='right')
        if hi <= lo:
            continue
        j  = np.arange(lo, hi)
        dx = _epicentral_km(left.lat[i], left.lon[i], lat_r[j], lon_r[j])
        ok = dx <= PAIR_DX_MAX
        candidates += [(abs(tr[jj] - tl[i]), d, i, jj) for jj, d in zip(j[ok], dx[ok])]
    candidates.sort()
    used_l, used_r, rows = set(), set(), []
    for dt, dx, i, j in candidates:
        if i in used_l or j in used_r:
            continue
        used_l.add(i)
        used_r.add(j)
        rows.append((dt, dx, left.depth[i], right.depth[j]))
    pairs = pd.DataFrame(rows, columns=['dt', 'dx', 'z_left', 'z_right'])
    pairs['dz'] = pairs.z_left - pairs.z_right
    return pairs


def _counts(values, rng):
    lo, hi, inc = rng
    edges = np.arange(lo, hi + inc / 2, inc)
    counts, _ = np.histogram(values, bins=edges)
    return edges, counts


def _nice_max(counts, step):
    return float(np.ceil(counts.max() * 1.08 / step) * step)


# ---------------------------------------------------------------------------
# Internal helpers — drawing
# ---------------------------------------------------------------------------

def _staircase(edges, counts):
    x = np.repeat(edges, 2)
    y = np.concatenate(([0.0], np.repeat(counts, 2).astype(float), [0.0]))
    return x, y


def _bars(fig, edges, counts, fill):
    """Bars as rectangles anchored on the baseline, with a thin gap between them."""
    widths = np.diff(edges)
    for x0, w, n in zip(edges[:-1], widths, counts):
        if n <= 0:
            continue
        g = 0.08 * w
        fig.plot(x=[x0 + g, x0 + w - g, x0 + w - g, x0 + g], y=[0, 0, n, n],
                 fill=fill, close=True)


def _hist_axes(fig, width, height, xr, ymax, xlabel, ylabel, xa, ya):
    fig.basemap(projection=f'X{width}c/{height}c', region=[xr[0], xr[1], 0, ymax],
                frame=['WS', f'xa{xa}f{xa / 2}+l{xlabel}', f'ya{ya}g{ya}+l{ylabel}'])


def _tag_above(fig, tag, font):
    fig.text(text=tag, position='TL', justify='BL', offset='-0.05c/0.12c',
             font=font, no_clip=True)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def generate_figure(parameters):
    """
    Draw the five-panel comparison of two source bulletins.

    Parameters
    ----------
    parameters : IgnLdgFullComparisonParams

    Returns
    -------
    dict with keys: output, outputs, n_events (map panels), n_events_region,
    n_pairs, n_out_depth, n_out_dz, n_out_dx
    """
    p      = parameters
    region = p.map_region if p.map_region else list(DEFAULT_REGION)
    tag_font = f'{p.font_tag},Helvetica-Bold,black'

    # --- data ---------------------------------------------------------------
    maps  = [read_bulletin(p.left, p.convert_mags), read_bulletin(p.right, p.convert_mags)]
    left  = _read_events(p.left, region)
    right = _read_events(p.right, region)
    pairs = _pair_events(left, right)
    print(f'{len(left)} {p.left_name} / {len(right)} {p.right_name} events in the map region, '
          f'{len(pairs)} pairs')
    if pairs.empty:
        raise RuntimeError(f'No {p.left_name}-{p.right_name} pair found: '
                           'check the time parsing of the bulletins.')

    # --- maps (a, b), as source_depth_maps.generate_figure -------------------
    panel_w = (p.width_cm - 1.0 - p.map_gap_cm) / 2          # 1 cm for the W labels
    scale   = panel_w / _ORIG_MAP_WIDTH
    proj    = f'M{panel_w:.4f}c'

    pg.config(FONT_ANNOT_PRIMARY=f'{p.font_annot},Helvetica,black',
              FONT_LABEL=f'{p.font_label},Helvetica,black',
              MAP_FRAME_TYPE='fancy+', MAP_FRAME_WIDTH='2.5p',
              MAP_TICK_LENGTH_PRIMARY='3p', MAP_ANNOT_OFFSET_PRIMARY='2p',
              MAP_LABEL_OFFSET='3p', MAP_GRID_PEN_PRIMARY=GRID_PEN)
    cpt = os.path.join(_PROJECT_ROOT, '.ign_ldg_full_comparison.cpt')
    with pg.config(COLOR_BACKGROUND='black', COLOR_FOREGROUND=ABOVE_SEA_COLOR):  # swapped by reverse
        pg.makecpt(cmap='viridis', series=[0, p.max_depth, 1], reverse=True, output=cpt)

    fig = pg.Figure()
    fig.shift_origin(xshift='1c', yshift=f'{-p.hist_dy_cm + 1.2:.2f}c')
    for i, (df, tag) in enumerate(zip(maps, 'ab')):
        if i == 1:
            fig.shift_origin(xshift=f'{panel_w + p.map_gap_cm:.4f}c')
        fig.basemap(region=region, projection=proj,
                    frame=['WSne' if i == 0 else 'wSne', 'xa1f0.5', 'ya1f0.5'])
        if p.dem:
            draw_relief_pygmt(fig, region, proj)
            fig.coast(shorelines=PYGMT_SHORELINE, resolution='i',
                      area_thresh='0/0/1', borders='1/0.5p,black')
        else:
            fig.coast(water='skyblue', land='#777777', resolution='i',
                      area_thresh='0/0/1', borders='1/0.5p,black')
        fig.plot(x=df.Longitude, y=df.Latitude, style='cc', size=_sizes(df.Magnitude, scale),
                 fill=df.Depth, cmap=cpt, transparency=30)
        fig.text(text=tag, position='TL', justify='TL', offset='0.2c/-0.15c', font=tag_font)
        if i == 0:   # scale bar on panel (a) only (KV-171)
            with pg.config(FONT_ANNOT_PRIMARY='7p', FONT_LABEL='7p', MAP_SCALE_HEIGHT='3p'):
                fig.basemap(map_scale='jBR+w50k+o0.3c/0.35c')

    fig.shift_origin(xshift=f'{-(panel_w + p.map_gap_cm):.4f}c')
    centre = (2 * panel_w + p.map_gap_cm) / 2
    fig.colorbar(cmap=cpt,
                 position=f'x{centre:.4f}c/-0.85c+w{0.6 * p.width_cm:.3f}c/0.22c+h+jTC+e',
                 frame=['xa5f1+lDepth (km)'])

    # --- histograms (c, d, e) --------------------------------------------------
    fig.shift_origin(xshift=f'{p.hist_dx_cm:.2f}c', yshift=f'{p.hist_dy_cm:.2f}c')
    with pg.config(MAP_FRAME_TYPE='plain', MAP_FRAME_PEN='0.6p,90/90/90',
                   MAP_TICK_PEN_PRIMARY='0.5p,90/90/90', MAP_TICK_LENGTH_PRIMARY='2.5p',
                   MAP_LABEL_OFFSET='4p'):
        # (c) depth distributions
        edges, c_left = _counts(left.depth, p.depth_range)
        _,     c_right = _counts(right.depth, p.depth_range)
        ymax = _nice_max(np.maximum(c_left, c_right), 500)
        _hist_axes(fig, p.hist_w_cm[0], p.hist_h_cm, p.depth_range[:2], ymax,
                   'Depth (km)', 'Events per 0.5 km', 5, 1000)
        for counts, color, label in ((c_left, COLOR_LEFT, f'{p.left_name} (a)'),
                                     (c_right, COLOR_RIGHT, f'{p.right_name} (b)')):
            x, y = _staircase(edges, counts)
            fig.plot(x=x, y=y, pen=f'1p,{color}', label=label)
        # smaller font and tighter spacing so the legend fits between two gridlines
        with pg.config(FONT_ANNOT_PRIMARY=f'{p.font_legend},Helvetica,black'):
            fig.legend(position='jTR+o0.1c/-0.06c+l0.9', box=False)
        _tag_above(fig, 'c', tag_font)

        # (d) depth difference of the paired events
        fig.shift_origin(xshift=f'{p.hist_w_cm[0] + p.hist_gap_cm:.3f}c')
        edges, counts = _counts(pairs.dz, p.dz_range)
        ymax = _nice_max(counts, 250)
        _hist_axes(fig, p.hist_w_cm[1], p.hist_h_cm, p.dz_range[:2], ymax,
                   f'Depth difference, {p.left_name} - {p.right_name} (km)',
                   'Paired events', 5, 500)
        _bars(fig, edges, counts, COLOR_PAIR)
        fig.plot(x=[0, 0], y=[0, ymax], pen=REF_PEN)
        _tag_above(fig, 'd', tag_font)

        # (e) epicentral distance of the paired events
        fig.shift_origin(xshift=f'{p.hist_w_cm[1] + p.hist_gap_cm:.3f}c')
        edges, counts = _counts(pairs.dx, p.dx_range)
        ymax = _nice_max(counts, 100)
        median_dx = float(pairs.dx.median())
        _hist_axes(fig, p.hist_w_cm[2], p.hist_h_cm, p.dx_range[:2], ymax,
                   'Epicentral distance (km)', 'Paired events', 5, 200)
        _bars(fig, edges, counts, COLOR_PAIR)
        fig.plot(x=[median_dx, median_dx], y=[0, ymax], pen=REF_PEN)
        _tag_above(fig, 'e', tag_font)

    base, _ = os.path.splitext(p.figSave)
    outputs = []
    for path in (f'{base}.png', f'{base}.pdf'):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        fig.savefig(path, dpi=300, crop=True)
        outputs.append(path)
        print(f'Figure saved @ {path}')
    try:
        os.remove(cpt)
    except OSError:
        pass

    summary = {
        'output':          outputs[0],
        'outputs':         outputs,
        'n_events':        [len(d) for d in maps],
        'n_events_region': [len(left), len(right)],
        'n_pairs':         len(pairs),
        'n_out_depth':     [int((~left.depth.between(*p.depth_range[:2])).sum()),
                            int((~right.depth.between(*p.depth_range[:2])).sum())],
        'n_out_dz':        int((~pairs.dz.between(*p.dz_range[:2])).sum()),
        'n_out_dx':        int((~pairs.dx.between(*p.dx_range[:2])).sum()),
        'median_dx':       median_dx,
        'median_dz':       float(pairs.dz.median()),
    }
    print({k: v for k, v in summary.items() if k not in ('output', 'outputs')})
    return summary


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Two source bulletins compared: depth maps, depth histograms, and '
                    'depth / epicentre differences of the earthquakes both report.'
    )
    parser.add_argument('--left',  default=_DEFAULT_LEFT,
                        help='Left bulletin, panel (a): a .obs, or archive.zip::member '
                             '(default: obs/IGN_20-25.obs)')
    parser.add_argument('--right', default=_DEFAULT_RIGHT,
                        help='Right bulletin, panel (b) (default: obs/LDG_20-25.obs)')
    parser.add_argument('--left-name',  default='IGN', help='Name of the left bulletin (default: IGN)')
    parser.add_argument('--right-name', default='LDG', help='Name of the right bulletin (default: LDG)')
    parser.add_argument('--output', default=_DEFAULT_OUTPUT,
                        help='Output path; both .png and .pdf are written '
                             '(default: complem_figures/ign_ldg_full_comparison/IGN_LDG_full.png)')
    parser.add_argument('--map-region', nargs=4, type=float,
                        metavar=('LON_MIN', 'LON_MAX', 'LAT_MIN', 'LAT_MAX'), default=None,
                        help=f'Map extent and selection region of panels c-e '
                             f'(default: {" ".join(str(v) for v in DEFAULT_REGION)})')
    parser.add_argument('--width-cm', type=float, default=16.0,
                        help='Printed figure width, i.e. your \\linewidth in cm (default: 16)')
    parser.add_argument('--max-depth', type=float, default=15.0,
                        help='Colour-bar saturation depth in km (default: 15)')
    parser.add_argument('--no-convert-mags', action='store_true',
                        help='Keep source magnitudes for the map symbol sizes')
    parser.add_argument('--no-dem', action='store_true',
                        help='Flat grey land and blue sea instead of the shaded relief')
    args = parser.parse_args()

    generate_figure(IgnLdgFullComparisonParams(
        left=args.left, right=args.right, figSave=args.output,
        left_name=args.left_name, right_name=args.right_name,
        map_region=args.map_region, width_cm=args.width_cm, max_depth=args.max_depth,
        convert_mags=not args.no_convert_mags, dem=not args.no_dem,
    ))


if __name__ == '__main__':
    main()

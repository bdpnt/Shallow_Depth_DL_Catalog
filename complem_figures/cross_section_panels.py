"""
cross_section_panels.py
=======================
Several depth sections along one profile, side by side (`cross_section.py
--no-map` draws one) — by default the Maladeta/Aneto profile before
relocation (a, flat grey: no uncertainty), after NonLinLoc (b) and after
NonLinLoc-SSST (c), the last two coloured by ERZ.

Layout
------
* The three panels are one figure, drawn at its printed size (`--width-cm`,
  default 16 cm = `\\linewidth` of an A4 page with 2.5 cm margins) with 7-8 pt
  fonts, so LaTeX includes it at scale 1 and the text stays legible.
* Each panel keeps the 1:1 distance/depth scale of the original.
* Depth labels on panel a only; one ERZ colour bar, to the right of the last
  panel; a bold tag (a, b, c) in each panel's top-right corner; the sea-level
  line drawn explicitly; the compass direction of each profile end (16 points)
  above the panel's top corners.
* Panels without uncertainty (METRIC 'none') are drawn grey, never in a colour
  that could read as a measurement.
* In panels coloured by a metric, the events that fail the quality filter
  (ERH or ERZ above `--uncert-h`/`--uncert-v`, or RMS ≥ 0.5 s) are drawn in light
  grey (`REJECTED_FILL`) behind the coloured ones, and counted in the printout
  (D4.2, BD-018).
* Where the North Pyrenean Fault (`faults/FNP.dat`) or one of the main
  structures (`faults/structures_lacan.dat`, the traces of `event_maps
  --structures`) crosses the profile axis, a brown triangle with an abbreviated
  name marks the crossing at the top of each panel (flat-Earth intersection).
  Files missing → no marker.
* Symbol size is the original 0.15 cm rescaled by panel width (the original
  panel is 10 cm wide), so the sections look as dense as before.
* Catalogue reading (formats 4, 5 and 6), the quality filter, the swath selection
  by `pygmt.project`, the draw order and the clipping to the colour range are
  those of `cross_section.py`. Format 6 reads the PDF expectation by default;
  `--solution maxlike` reads the maximum-likelihood hypocentre (see
  `event_maps.hypocentre_columns`). Events kept per panel are printed — in the
  swath (between the two ends) and shown (also within the depth range): state
  the shown count in the caption.
* Writes both a 600 dpi PNG (`--dpi`) and a vector PDF. The report uses the PNG:
  in the PDF, viewers draw each symbol outline at least one pixel wide, which
  muddies the colours when zoomed out.
* Also writes a location map `<output>_map.{png,pdf}` (`event_maps.generate_figure`)
  placing the section in the range: the seismicity of `--map-bulletin`
  (default RESULT/SSST_result.csv, whatever the panels show; same
  `--solution` for a CSV), unfiltered, coloured by depth, over the report extent
  (`event_maps.REPORT_REGION`), with the swath (box) and the axis (line), and a
  bottom-left inset zoomed on the profile showing its end directions (SW / NE...);
  both carry the QAFI v4 fault traces (`event_maps` `faults`, Iberian only).

Usage
-----
    conda run -n pygmt_env python complem_figures/cross_section_panels.py

    # other panels / profile: --panel CATALOG FORMAT METRIC, repeatable (METRIC 'none' = flat colour)
    conda run -n pygmt_env python complem_figures/cross_section_panels.py \\
        --panel obs/GLOBAL.obs 4 none \\
        --panel RESULT/NLL_result.csv 6 erv \\
        --panel RESULT/SSST_result.csv 6 erv \\
        --lon0 0.6852 --lat0 42.6 --azimut 44 --length 12 --width 3 --depth-max 12 \\
        --output complem_figures/cross_section/Aneto.png

    # Arette (Chaînons Béarnais): before relocation, NonLinLoc-SSST, Chevrot et al. (2024)
    conda run -n pygmt_env python complem_figures/cross_section_panels.py \\
        --panel obs/GLOBAL.obs 4 none \\
        --panel RESULT/SSST_result.csv 6 erv \\
        --panel org_catalogs/catalogue_arette_3D_Chevrot.csv 5 none \\
        --lon0 -0.6275 --lat0 43.0 --azimut 0 --length 16 --width 8 --depth-max 18 \\
        --tag-position BL --output complem_figures/cross_section/Arette.png

    # Andorra: before relocation, NonLinLoc, NonLinLoc-SSST (default panels)
    conda run -n pygmt_env python complem_figures/cross_section_panels.py \\
        --lon0 1.4 --lat0 42.48 --azimut 32 --length 10 --width 3 --depth-max 15 \\
        --output complem_figures/cross_section/Andorra.png
"""

import argparse
import os
import sys
import tempfile
from dataclasses import dataclass, field
from typing import List, Tuple

import numpy as np
import pandas as pd
import pygmt

_MODULE_DIR   = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.dirname(_MODULE_DIR)

if _PROJECT_ROOT not in sys.path:
    sys.path.insert(0, _PROJECT_ROOT)
from complem_figures.cross_section import (  # noqa: E402
    NO_INFO_FILL, _dest_point, label_profile_ends)
from complem_figures.event_maps import (  # noqa: E402
    REPORT_REGION, EventMapsParams, hypocentre_columns)
from complem_figures.event_maps import generate_figure as event_map  # noqa: E402

_ORIG_PANEL_W     = 10.0        # cm, cross_section.py panel width
_ORIG_SYMBOL      = 0.15        # cm
_PANEL_TOP        = -1.0        # km, as cross_section.py
REJECTED_FILL     = 'gray80'    # events failing the quality filter (metric panels)

DEFAULT_PANELS = [
    ('obs/GLOBAL.obs',         4, 'none'),
    ('RESULT/NLL_result.csv',  6, 'erv'),
    ('RESULT/SSST_result.csv', 6, 'erv'),
]


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class CrossSectionPanelsParams:
    panels:       List[Tuple[str, int, str]] = field(default_factory=lambda: list(DEFAULT_PANELS))
    save_file:    str   = 'complem_figures/cross_section/Aneto.png'
    lon0:         float = 0.6852      # Aneto profile of the report
    lat0:         float = 42.6
    azimut:       float = 44.0
    length:       float = 12.0
    half_width:   float = 3.0
    depth_max:    float = 12.0
    uncert_h:     float = 1.0
    uncert_v:     float = 1.0
    width_cm:     float = 16.0
    size_factor:  float = 1.0
    tags:         str   = 'abc'
    tag_position: str   = 'TR'     # GMT justification code of the tag corner
    solution:     str   = 'expect'   # format 6: 'expect' | 'maxlike'
    map_bulletin: str   = 'RESULT/SSST_result.csv'   # location map catalogue (.csv or .obs)
    dpi:          int   = 600      # PNG resolution of the sections


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _metric_style(name, uncert_h, uncert_v):
    """cross_section._metric_style restricted to the error metrics."""
    if name == 'erv':
        return dict(cmap='magma', series=[0, uncert_v], reverse=True,
                    label='ERZ (km)', higher_is_better=False)
    if name == 'erh':
        return dict(cmap='magma', series=[0, uncert_h], reverse=True,
                    label='ERH (km)', higher_is_better=False)
    raise ValueError(f'unsupported metric {name!r} (erv, erh or none)')


def _read_catalog(path, fmt, uncert_h, uncert_v, solution='expect'):
    """Formats 4 (.obs), 5 (Chevrot CSV) and 6 (RESULT/*.csv) of cross_section.py, then its quality filter."""
    if fmt == 6:
        df    = pd.read_csv(path)
        lat_col, lon_col, depth_col = hypocentre_columns(df, solution)
        lon   = df[lon_col].to_numpy()
        lat   = df[lat_col].to_numpy()
        depth = df[depth_col].to_numpy()
        erh   = df['true_erh'].to_numpy()
        erv   = df['true_erz'].to_numpy()
        rms   = df['RMS'].to_numpy()
    elif fmt == 5:   # Chevrot CSV: #YEAR MONTH DAY HOUR MINUTE SECOND LAT LON DEPTH MAG
        data  = np.loadtxt(path, comments='#', ndmin=2)
        lat, lon, depth = data[:, 6], data[:, 7], data[:, 8]
        erh = erv = rms = np.full(len(depth), -1.0)
    elif fmt == 4:
        lat, lon, depth = [], [], []
        with open(path, 'r') as f:
            for line in f:
                if line.startswith('# '):
                    d = line[2:].split()
                    lat.append(float(d[6]))
                    lon.append(float(d[7]))
                    depth.append(float(d[8]))
        lat, lon, depth = np.array(lat), np.array(lon), np.array(depth)
        erh = erv = rms = np.full(len(depth), -1.0)
    else:
        raise ValueError(f'format {fmt} not supported here (4, 5 or 6)')

    mask = (erv < uncert_v) & (erh < uncert_h) & (rms < 0.5)
    rej  = ~mask & np.isfinite(depth)
    return (lon[mask], lat[mask], depth[mask], {'erh': erh[mask], 'erv': erv[mask]},
            (lon[rej], lat[rej], depth[rej]))


def _project(lon, lat, depth, cval, p0, p1, half_width, workdir):
    """
    Swath selection by pygmt.project (pz convention, km), restricted to the
    segment between the two ends (length='limit', GMT -Lw). Without it the
    whole infinite strip came back: the frame hid the extra events, but the
    printed counts included them (Andorra SSST: 773 instead of 488).
    """
    cross_file = os.path.join(workdir, 'cross.dat')
    pygmt.project(
        data=np.column_stack((lon, lat, depth, cval)),
        center=list(p0), endpoint=list(p1),
        width=[-half_width, half_width], length='limit',
        convention='pz', unit=True,
        outfile=cross_file, output_type='file',
    )
    if not os.path.exists(cross_file) or os.path.getsize(cross_file) == 0:
        return np.empty((0, 3))
    return np.loadtxt(cross_file, ndmin=2)


# --- surface crossings of the Fig. 3.1 fault traces (event_maps --structures) ---
_FAULT_FILES = [os.path.join(_PROJECT_ROOT, 'faults', 'structures_lacan.dat'),
                os.path.join(_PROJECT_ROOT, 'faults', 'FNP.dat')]


def _read_traces(path):
    segs, name, cur = [], 'NPF' if path.endswith('FNP.dat') else None, []
    for line in open(path):
        if line.startswith('#'):
            continue
        if line.startswith('>'):
            if cur:
                segs.append((name, cur))
            cur = []
            t = line[1:].strip()
            if t and not path.endswith('FNP.dat'):
                part = t.split(' - ')[1] if ' - ' in t else t
                name = ''.join(w[0].upper() for w in part.replace('(', '').split() if w[0].isalpha())
            continue
        f = line.split()
        if len(f) >= 2:
            try:
                cur.append((float(f[0]), float(f[1])))
            except ValueError:
                pass
    if cur:
        segs.append((name, cur))
    return segs


def fault_crossings(lon0, lat0, lon1, lat1, length):
    """(distance along the profile in km, label) where a trace crosses the profile axis (flat Earth)."""
    k = np.cos(np.radians(lat0)) * 111.19
    P1 = ((lon1 - lon0) * k, (lat1 - lat0) * 111.19)
    out = []
    for path in _FAULT_FILES:
        if not os.path.exists(path):   # faults/ is not versioned
            continue
        for name, pts in _read_traces(path):
            for (a, b), (c, d) in zip(pts[:-1], pts[1:]):
                A = ((a - lon0) * k, (b - lat0) * 111.19)
                B = ((c - lon0) * k, (d - lat0) * 111.19)
                den = P1[0] * (B[1] - A[1]) - P1[1] * (B[0] - A[0])
                if abs(den) < 1e-12:
                    continue
                t = (A[0] * (B[1] - A[1]) - A[1] * (B[0] - A[0])) / den
                u = (A[0] * P1[1] - A[1] * P1[0]) / den
                if 0 <= t <= 1 and 0 <= u <= 1:
                    out.append((t * length, name or '?'))
    return out


def _location_map(parameters, base):
    """
    Companion map placing the section in the range: the seismicity of
    parameters.map_bulletin (SSST by default, independent of the panels;
    unfiltered, same --solution for a CSV) over the report extent
    (event_maps.REPORT_REGION), with the swath (box) and the axis (line),
    drawn solid and thick enough to stay visible at that scale.
    """
    bulletin = parameters.map_bulletin
    bulletin = bulletin if os.path.isabs(bulletin) else os.path.join(_PROJECT_ROOT, bulletin)

    return event_map(EventMapsParams(
        fileBulletin = bulletin,
        figSave      = f'{base}_map.png',
        map_region   = list(REPORT_REGION),
        no_filter    = True,
        axis_pen     = '1.5p,red',
        box_pen      = '0.8p,red',
        inset_corners = ['BL'],
        faults       = True,     # QAFI v4, Iberian only: nothing north of ~43.14 N
        solution     = parameters.solution if bulletin.endswith('.csv') else 'expect',
        profiles     = [(parameters.lon0, parameters.lat0, parameters.azimut,
                         parameters.length, parameters.half_width)],
    ))['outputs']


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def generate_figure(parameters):
    n_panels = len(parameters.panels)
    p0 = (parameters.lon0, parameters.lat0)
    p1 = _dest_point(parameters.lon0, parameters.lat0, parameters.azimut, parameters.length)

    left, gap, cbar_block = 1.0, 0.3, 1.9          # cm
    has_cbar = any(m != 'none' for _, _, m in parameters.panels)
    panel_w  = (parameters.width_cm - left - gap * (n_panels - 1)
                - (cbar_block if has_cbar else 0.2)) / n_panels
    panel_h  = panel_w * (parameters.depth_max - _PANEL_TOP) / parameters.length   # 1:1
    # annotate every 2 km when 2 km spans at least 0.6 cm on the page, else every 5 km,
    # so 7 pt labels never crowd (1:1 scale: the same cm/km on both axes)
    cm_per_km = panel_w / parameters.length
    xa = ya = 2 if 2 * cm_per_km >= 0.6 else 5
    symbol   = _ORIG_SYMBOL * panel_w / _ORIG_PANEL_W * parameters.size_factor

    pygmt.config(
        FONT_ANNOT_PRIMARY='7p,Helvetica,black',
        FONT_LABEL='8p,Helvetica,black',
        MAP_FRAME_PEN='0.6p,black',
        MAP_TICK_PEN_PRIMARY='0.5p,black',
        MAP_TICK_LENGTH_PRIMARY='2.5p',
        MAP_ANNOT_OFFSET_PRIMARY='2p',
        MAP_LABEL_OFFSET='3p',
    )

    fig    = pygmt.Figure()
    counts = []
    style  = None
    with tempfile.TemporaryDirectory() as workdir:
        for i, (path, fmt, metric) in enumerate(parameters.panels):
            if i == 0:
                fig.shift_origin(xshift=f'{left}c', yshift='1.2c')
            else:
                fig.shift_origin(xshift=f'{panel_w + gap:.4f}c')

            lon, lat, depth, metrics, rejected = _read_catalog(
                os.path.join(_PROJECT_ROOT, path) if not os.path.isabs(path) else path,
                fmt, parameters.uncert_h, parameters.uncert_v, parameters.solution)
            cvals = metrics[metric] if metric != 'none' else np.zeros_like(depth)
            data  = _project(lon, lat, depth, cvals, p0, p1, parameters.half_width, workdir)
            counts.append(len(data))

            fig.basemap(
                projection=f'X{panel_w:.4f}c/-{panel_h:.4f}c',
                region=[0, parameters.length, _PANEL_TOP, parameters.depth_max],
                frame=[f'xa{xa}f1+lDistance (km)',
                       f'ya{ya}f1+lDepth (km)' if i == 0 else f'ya{ya}f1',
                       'WSen' if i == 0 else 'wSen'],
            )
            fig.plot(x=[0, parameters.length], y=[0, 0], pen='0.25p,gray50')
            label_profile_ends(fig, parameters.azimut, '8p,Helvetica-Bold,black')
            for dist, name in fault_crossings(p0[0], p0[1], p1[0], p1[1], parameters.length):
                fig.plot(x=[dist], y=[_PANEL_TOP], style='i0.22c', fill='140/60/20',
                         pen='0.3p,black', no_clip=True)
                fig.text(x=dist, y=_PANEL_TOP, text=name, font='6p,Helvetica-Bold,140/60/20',
                         justify='TC', offset='0c/-0.18c', no_clip=True)
                if i == 0:
                    print(f'fault crossing: {name} at {dist:.2f} km')

            n_rej = 0
            if metric != 'none' and len(rejected[0]):
                rdata = _project(*rejected, np.zeros_like(rejected[2]), p0, p1,
                                 parameters.half_width, workdir)
                n_rej = len(rdata)
                if n_rej:
                    fig.plot(x=rdata[:, 0], y=rdata[:, 1], style=f'c{symbol:.4f}c',
                             fill=REJECTED_FILL, pen='0.1p,gray55')
            if len(data):
                X, Z, cval = data[:, 0], data[:, 1], data[:, 2]
                if metric == 'none':
                    fig.plot(x=X, y=Z, style=f'c{symbol:.4f}c', fill=NO_INFO_FILL, pen='0.15p,black')
                else:
                    style = _metric_style(metric, parameters.uncert_h, parameters.uncert_v)
                    order = np.argsort(cval)
                    if not style['higher_is_better']:
                        order = order[::-1]            # worst first, best on top
                    shown = np.clip(cval[order], *style['series'])
                    pygmt.makecpt(cmap=style['cmap'], series=style['series'],
                                  reverse=style['reverse'])
                    fig.plot(x=X[order], y=Z[order], style=f'c{symbol:.4f}c',
                             fill=shown, cmap=True, pen='0.15p,black')

            tag = parameters.tags[i] if i < len(parameters.tags) else ''
            if tag:
                pos = parameters.tag_position
                dx  = '-0.12c' if pos[1] == 'R' else '0.12c'
                dy  = '-0.08c' if pos[0] == 'T' else '0.08c'
                fig.text(text=tag, position=pos, justify=pos, offset=f'{dx}/{dy}',
                         font='10p,Helvetica-Bold,black')
            visible = int(((data[:, 1] >= _PANEL_TOP) & (data[:, 1] <= parameters.depth_max)).sum()
                          if len(data) else 0)
            print(f'panel {tag or i}: {path} (format {fmt}, {metric}) — '
                  f'{len(lon)} events after filter, {len(data)} in the swath, '
                  f'{visible} shown ({_PANEL_TOP:g}-{parameters.depth_max:g} km); '
                  f'{n_rej} above the uncertainty filter in the swath, drawn grey')

    if style is not None:
        pygmt.makecpt(cmap=style['cmap'], series=style['series'], reverse=style['reverse'])
        # full panel height, clear of the frame ticks, label along the bar
        fig.colorbar(frame=[f"xa0.2f0.1+l{style['label']}"],
                     position=f'JMR+w{panel_h:.3f}c/0.3c+o0.45c/0c+v')

    base, _ = os.path.splitext(parameters.save_file)
    base    = base if os.path.isabs(base) else os.path.join(_PROJECT_ROOT, base)
    os.makedirs(os.path.dirname(base), exist_ok=True)
    outputs = []
    for path in (f'{base}.png', f'{base}.pdf'):
        fig.savefig(path, dpi=parameters.dpi, crop=True)
        outputs.append(path)
        print(f'Figure saved @ {path}')
    return {'output': outputs[0], 'outputs': outputs, 'counts': counts,
            'map': _location_map(parameters, base)}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Side-by-side depth sections along one profile (default: Aneto, before / NLL / NLL-SSST).')
    parser.add_argument('--panel', action='append', nargs=3,
                        metavar=('CATALOG', 'FORMAT', 'METRIC'), default=None,
                        help="repeatable; FORMAT 4 (.obs), 5 (Chevrot CSV) or 6 (RESULT/*.csv); "
                             "METRIC erv, erh or none (flat colour). Default: "
                             "GLOBAL.obs 4 none, NLL_result.csv 6 erv, SSST_result.csv 6 erv")
    parser.add_argument('--output', default='complem_figures/cross_section/Aneto.png',
                        help='both .png and .pdf are written (default: %(default)s)')
    parser.add_argument('--lon0',      type=float, default=0.6852)
    parser.add_argument('--lat0',      type=float, default=42.6)
    parser.add_argument('--azimut',    type=float, default=44.0)
    parser.add_argument('--length',    type=float, default=12.0, help='km (default: 12)')
    parser.add_argument('--width',     type=float, default=3.0, help='half-width, km (default: 3)')
    parser.add_argument('--depth-max', type=float, default=12.0, help='km (default: 12)')
    parser.add_argument('--uncert-h',  type=float, default=1.0,
                        help='ERH filter in km, format 6 only (default: 1.0)')
    parser.add_argument('--uncert-v',  type=float, default=1.0,
                        help='ERZ filter and colour-bar maximum in km, format 6 only (default: 1.0)')
    parser.add_argument('--width-cm',  type=float, default=16.0,
                        help='printed width, i.e. your \\linewidth in cm (default: 16)')
    parser.add_argument('--size-factor', type=float, default=1.0,
                        help='extra multiplier on symbol size (default: 1)')
    parser.add_argument('--solution', default='expect', choices=['expect', 'maxlike'],
                        help='Hypocentre read from a format-6 CSV: PDF expectation (default) '
                             'or maximum likelihood')
    parser.add_argument('--map-bulletin', default='RESULT/SSST_result.csv',
                        help='catalogue of the location map, RESULT/*.csv or .obs, '
                             'independent of the panels (default: %(default)s)')
    parser.add_argument('--tags', default='abc', help='panel tags, one character each ("" for none)')
    parser.add_argument('--tag-position', default='TR', choices=['TL', 'TR', 'BL', 'BR'],
                        help='panel corner holding the tag (default: TR)')
    parser.add_argument('--dpi', type=int, default=600,
                        help='PNG resolution of the sections (default: 600)')
    args = parser.parse_args()

    panels = ([(c, int(f), m) for c, f, m in args.panel] if args.panel else list(DEFAULT_PANELS))
    generate_figure(CrossSectionPanelsParams(
        panels=panels, save_file=args.output,
        lon0=args.lon0, lat0=args.lat0, azimut=args.azimut, length=args.length,
        half_width=args.width, depth_max=args.depth_max,
        uncert_h=args.uncert_h, uncert_v=args.uncert_v,
        width_cm=args.width_cm, size_factor=args.size_factor, tags=args.tags,
        tag_position=args.tag_position, solution=args.solution,
        map_bulletin=args.map_bulletin, dpi=args.dpi,
    ))


if __name__ == '__main__':
    main()

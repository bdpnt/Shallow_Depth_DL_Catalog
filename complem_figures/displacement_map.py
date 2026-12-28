"""
displacement_map.py
============================
How far, and which way, the hypocentres moved between two relocations.

Matches two RESULT/*.csv catalogues on `publicId` (default: NonLinLoc
RESULT/NLL_result.csv -> NonLinLoc-SSST RESULT/SSST_result.csv), both read at
the PDF expectation (`expect_lat`/`expect_lon`/`expect_z`), and maps on the
report extent (Fig. 3.1):
  (a) the windowed median of the 3-D distance moved, with arrows of the median
      horizontal move per 0.25 deg cell (window radius 0.125 deg of latitude,
      >= 20 events; it reaches 0.17 deg east and west, so neighbouring arrows
      share some events);
  (b) the windowed median of the depth change (> 0: deeper after).
Same windowed-median method as `ssst_corrections.make_displacement_map`
(`windowed_median_map`). Relief and borders from `basemap_lines`. Prints the
3-D, horizontal and vertical move statistics quoted in the caption.
D4.2 Fig. S.4 (review item IM-135). seisbench_env, matplotlib only.

Usage
-----
    python complem_figures/displacement_map.py

    # Other pair of relocations
    python complem_figures/displacement_map.py \\
        --before RESULT/NLL_result.csv --after RESULT/SSST_result.csv \\
        --output complem_figures/displacement_map/displacement_nll_ssst.png
"""

import argparse
import os
import sys
from dataclasses import dataclass

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


# ---------------------------------------------------------------------------
# Module paths
# ---------------------------------------------------------------------------

_MODULE_DIR   = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.dirname(_MODULE_DIR)

if _PROJECT_ROOT not in sys.path:
    sys.path.insert(0, _PROJECT_ROOT)
from complem_figures.basemap_lines import draw_basemap_lines, draw_relief  # noqa: E402
from complem_figures.ssst_corrections import _style, windowed_median_map  # noqa: E402


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_EXTENT  = (-2.5, 3.4, 41.75, 43.75)   # lon min, lon max, lat min, lat max (as Fig. 3.1)
_COLUMNS = ['publicId', 'expect_lat', 'expect_lon', 'expect_z']
_KM_DEG  = 111.19
_CM      = 1 / 2.54
_KEY_X   = -1.56   # arrow-key tip (labelpos 'E' pivots on the tip): tail at the 50 km bar start


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class DisplacementMapParams:
    file_before: str = os.path.join(_PROJECT_ROOT, 'RESULT', 'NLL_result.csv')
    file_after:  str = os.path.join(_PROJECT_ROOT, 'RESULT', 'SSST_result.csv')
    figSave:     str = os.path.join(_MODULE_DIR, 'displacement_map', 'displacement_nll_ssst.png')


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _frame(ax, letter, aspect):
    ax.set_xlim(_EXTENT[:2])
    ax.set_ylim(_EXTENT[2:])
    ax.set_aspect(aspect)
    draw_relief(ax, verbose=True)
    draw_basemap_lines(ax, zorder=4)
    ax.set_xticks(range(-2, 4))
    ax.set_yticks([42, 42.5, 43, 43.5])
    ax.set_xticklabels([f'{abs(v)}°{"W" if v < 0 else "E" if v > 0 else ""}' for v in range(-2, 4)])
    ax.set_yticklabels([f'{v:g}°N' for v in [42, 42.5, 43, 43.5]])
    ax.text(0.01, 0.97, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', va='top')
    # plain 50 km scale bar, bottom left
    x0, y0 = -2.35, 41.88
    length = 50 / (_KM_DEG * np.cos(np.deg2rad(y0)))
    ax.plot([x0, x0 + length], [y0, y0], color='k', lw=1.2, solid_capstyle='butt', zorder=6)
    ax.text(x0 + length / 2, y0 + 0.04, '50 km', ha='center', va='bottom', fontsize=7, zorder=6)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def generate_figure(parameters):
    """
    Draw the two-panel displacement map.

    Parameters
    ----------
    parameters : DisplacementMapParams

    Returns
    -------
    dict with keys: output, n_matched, median_3d_km, median_h_km, median_dz_km
    """
    a = pd.read_csv(parameters.file_before, usecols=_COLUMNS)
    b = pd.read_csv(parameters.file_after,  usecols=_COLUMNS)
    m = a.merge(b, on='publicId', suffixes=('_0', '_1')).dropna()

    lat = m.expect_lat_1.to_numpy()
    lon = m.expect_lon_1.to_numpy()
    k   = _KM_DEG * np.cos(np.deg2rad(m.expect_lat_0.to_numpy()))
    dx  = (m.expect_lon_1 - m.expect_lon_0).to_numpy() * k
    dy  = (m.expect_lat_1 - m.expect_lat_0).to_numpy() * _KM_DEG
    dz  = (m.expect_z_1 - m.expect_z_0).to_numpy()          # > 0: deeper after
    dh  = np.hypot(dx, dy)
    d3  = np.sqrt(dh ** 2 + dz ** 2)

    print(f'before {len(a)} events, after {len(b)}, matched {len(m)}')
    print(f'3-D move: median {np.median(d3):.2f} km, p90 {np.percentile(d3, 90):.2f}, max {d3.max():.1f}')
    print(f'horizontal: median {np.median(dh):.2f} km; vertical |dz|: median {np.median(np.abs(dz)):.2f} km')
    print(f'dz: median {np.median(dz):+.2f} km, deeper {100 * (dz > 0).mean():.1f} %')

    lat_bins, lon_bins, g_d = windowed_median_map(lat, lon, d3)
    _, _, g_z = windowed_median_map(lat, lon, dz)
    q_lat, q_lon, g_dx = windowed_median_map(lat, lon, dx, bin_size=0.25, radius=0.125, min_count=20)
    _, _, g_dy = windowed_median_map(lat, lon, dy, bin_size=0.25, radius=0.125, min_count=20)

    _style()
    fig, axes = plt.subplots(2, 1, figsize=(16 * _CM, 14.5 * _CM), layout='constrained')
    aspect = 1.0 / np.cos(np.deg2rad(0.5 * (_EXTENT[2] + _EXTENT[3])))

    ax = axes[0]
    _frame(ax, 'a', aspect)
    mesh = ax.pcolormesh(lon_bins, lat_bins, np.ma.masked_invalid(g_d), cmap='inferno_r',
                         vmin=0, vmax=float(np.nanpercentile(g_d, 98)), shading='flat',
                         rasterized=True, zorder=3, alpha=0.9)
    cb = fig.colorbar(mesh, ax=ax, shrink=0.85, extend='max', pad=0.01)
    cb.set_label('Median distance moved (km)')
    qx, qy = np.meshgrid(q_lon[:-1] + 0.125, q_lat[:-1] + 0.125)
    ok = np.isfinite(g_dx) & np.isfinite(g_dy)
    qv = ax.quiver(qx[ok], qy[ok], g_dx[ok], g_dy[ok], color='#00d2ff', angles='xy', clip_on=True,
                   scale=15, width=0.003, edgecolor='k', linewidth=0.3, zorder=5)
    ax.quiverkey(qv, _KEY_X, 42.15, 2, '2 km', labelpos='E', coordinates='data',
                 fontproperties={'size': 7})

    ax = axes[1]
    _frame(ax, 'b', aspect)
    vz = float(np.nanpercentile(np.abs(g_z), 98))
    mesh = ax.pcolormesh(lon_bins, lat_bins, np.ma.masked_invalid(g_z), cmap='RdBu_r',
                         vmin=-vz, vmax=vz, shading='flat', rasterized=True, zorder=3, alpha=0.9)
    cb = fig.colorbar(mesh, ax=ax, shrink=0.85, extend='both', pad=0.01)
    cb.set_label('Median depth change (km)\n(> 0: deeper)')

    base, _ = os.path.splitext(parameters.figSave)
    os.makedirs(os.path.dirname(base), exist_ok=True)
    outputs = []
    for ext in ('png', 'pdf'):
        fig.savefig(f'{base}.{ext}', dpi=300)
        outputs.append(f'{base}.{ext}')
        print('Figure saved @', f'{base}.{ext}')
    plt.close(fig)

    return {
        'output':       outputs,
        'n_matched':    len(m),
        'median_3d_km': float(np.median(d3)),
        'median_h_km':  float(np.median(dh)),
        'median_dz_km': float(np.median(dz)),
    }


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Map of the hypocentre moves between two relocations (default NLL -> NLL-SSST).')
    parser.add_argument('--before', default=DisplacementMapParams.file_before,
                        help='Catalogue before (default: RESULT/NLL_result.csv)')
    parser.add_argument('--after',  default=DisplacementMapParams.file_after,
                        help='Catalogue after (default: RESULT/SSST_result.csv)')
    parser.add_argument('--output', default=DisplacementMapParams.figSave,
                        help='Output .png; the .pdf is written alongside '
                             '(default: complem_figures/displacement_map/displacement_nll_ssst.png)')
    args = parser.parse_args()
    generate_figure(DisplacementMapParams(file_before=args.before, file_after=args.after,
                                          figSave=args.output))


if __name__ == '__main__':
    main()

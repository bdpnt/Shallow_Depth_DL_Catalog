"""
pdf_metrics.py
============================
Per-event location-PDF quality metrics, computed from the NonLinLoc `.scat`
scatter clouds of the final SSST relocation and appended to a merged result CSV.

The metrics answer one question: does the confidence ellipsoid NLLoc reports
actually represent the posterior it was derived from? They measure internal
*consistency*, not accuracy — velocity-model error is a bias none of them can
see. Definitions as in D4.2 (v3, Sect. 3.2, Eqs. 3.4–3.5):

  C68          fraction of posterior samples inside the nominal one-sigma (68.27 %)
               ellipsoid, i.e. with squared Mahalanobis distance <= chi2_3(0.6827)
  C68_sigma_n  scatter of C68 over Gaussian clouds of the same sample count n
               (simulated: the ellipsoid is fitted to the very samples tested, so
               the spread is not binomial)
  Psi          standardized coverage deviation (C68 - 0.6827) / C68_sigma_n;
               > 0 conservative, < 0 over-confident; flagged when Psi < -2
  eta          secondary-peak ratio: the depth samples are smoothed into a
               density f (0.05 km bins, Gaussian kernel sigma = 0.5 km, cut at
               4 sigma); eta = f(z_out) / f(z_max), z_max the highest peak of f
               and z_out the highest peak outside [z - ERZ, z + ERZ], with z the
               reported depth (expect_z) and ERZ = true_erz. 0 when no peak lies
               outside, 1 when the highest peak itself does; flagged when
               eta >= 0.10 (threshold calibrated in the report by injecting
               secondary maxima)

The flags are not stored: `export_quakeml.classify` applies the two thresholds
(PSI_FLAG, ETA_FLAG, from NLL_run/quality_flags.py) when it sets `pyr:usable`.

Earlier versions wrote the negentropy J, an exp(-J) also named Psi, its null
J_null_p95, and a Hartigan dip test (dip_stat, dip_pval, dip_sep_km,
dip_reject). They are gone, and a re-run drops them from an old CSV
(LEGACY_COLUMNS) so the old exp(-J) can never be read as the new Psi.

Once the columns are written, the same run also saves the diagnostic figures that
show how Psi and eta relate to the classical quality indicators (RMS, Nphs, Gap,
Dist, depth), how the reported error (true_erh/true_erz) relates to both, and
how everything varies in space, in complem_figures/pdf_metrics/.

Environment: seisbench_env. The figures additionally need
matplotlib/seaborn/plotly, all imported lazily so a missing plotting stack can
never cost the metrics.

Usage
-----
    python NLL_run/pdf_metrics.py --run-name ssst_run2
    python NLL_run/pdf_metrics.py --run-name ssst_run2 --output /tmp/annotated.csv
    python NLL_run/pdf_metrics.py --run-name ssst_run2 --figures false
"""

import argparse
import glob
import itertools
import logging
import os
import re
import struct
import sys
from dataclasses import dataclass, field
from datetime import datetime
from functools import partial

import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2dist
from scipy.stats import rankdata, spearmanr

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from complem_figures.basemap_lines import draw_relief  # noqa: E402
from NLL_run.quality_flags import ETA_FLAG, PSI_FLAG  # noqa: E402

# ---------------------------------------------------------------------------
# Module paths
# ---------------------------------------------------------------------------

_MODULE_DIR      = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT    = os.path.dirname(_MODULE_DIR)
_DEFAULT_LOG_DIR = os.path.join(_MODULE_DIR, 'console_output')
_DEFAULT_FIG_DIR = os.path.join(_PROJECT_ROOT, 'complem_figures', 'pdf_metrics')

logger = logging.getLogger('pdf_metrics')

# Columns this module writes. Listed so a re-run can drop them before
# recomputing, which is what keeps the CLI idempotent.
METRIC_COLUMNS = ['ellipsoidVolume', 'n_scat', 'C68', 'C68_sigma_n', 'Psi', 'eta']

# Written by earlier versions (negentropy, exp(-J) also named Psi, dip test):
# dropped on a re-run. 'Psi' is in both lists: an old CSV's Psi is exp(-J).
LEGACY_COLUMNS = ['J', 'Psi', 'J_null_p95', 'dip_stat', 'dip_pval', 'dip_sep_km', 'dip_reject']

_NULL_SIMS    = 500    # Gaussian clouds simulated per distinct n

_ETA_SIGMA_KM = 0.5    # Gaussian kernel of the smoothed depth density
_ETA_BIN_KM   = 0.05   # histogram bin the kernel is convolved with
_ETA_CUT      = 4.0    # kernel truncated at this many sigma

# Coverage the confidence ellipsoid is built for: erf(1/sqrt(2)) = 0.6827, exactly
# one sigma, not a flat 0.68 — the same constant merge_regional_results.py scales
# true_erh/true_erz with. It sets both the ellipsoid C68 is measured against and
# the value C68 is compared to, so the two cannot drift apart.
_NOMINAL_COVERAGE = 0.6827
_CHI2_68_3DOF = chi2dist.ppf(_NOMINAL_COVERAGE, df=3)
_GAUSS_ENTROPY_3D = 0.5 * 3 * np.log(2 * np.pi * np.e)   # 4.2568 nats


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class PdfMetricsParams:
    result_csv: str
    ssst_root:  str
    run_name:   str
    zones:      list = field(default_factory=lambda: ['1', '2', '3', '4', '5', '6'])
    output:     str = None      # None -> rewrite result_csv in place
    log_dir:    str = None
    figures:    bool = True
    figure_dir: str = None      # None -> complem_figures/pdf_metrics/
    dem:        bool = True     # shaded relief under the two map figures


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------

def _setup_logger(log_dir):
    os.makedirs(log_dir, exist_ok=True)
    basename  = os.path.splitext(os.path.basename(__file__))[0]
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    log_path  = os.path.join(log_dir, f"{basename}_{timestamp}.log")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    handler = logging.FileHandler(log_path, encoding='utf-8')
    handler.setFormatter(logging.Formatter('%(levelname)s %(message)s'))
    logger.addHandler(handler)
    return log_path


# ---------------------------------------------------------------------------
# .scat reader
# ---------------------------------------------------------------------------

# NLLoc scatter file: int32 nSamples, 12 unused bytes, then nSamples records of
# 4 float32 (x, y, z, log-likelihood), x/y/z in the local Lambert km frame.
_SCAT_DTYPE = np.dtype([('x', '<f4'), ('y', '<f4'), ('z', '<f4'), ('pdf', '<f4')])
_SCAT_HEADER_BYTES = 16


def read_scat(path):
    """
    Read a NonLinLoc .scat file into a structured array (fields x, y, z, pdf).

    Drop-in replacement for obspy.io.nlloc.util.read_nlloc_scatter, which is
    unusable here: it does `np.fromfile(...)[4:]`, dropping the first four
    16-byte *records* where the header is a single 16-byte record — silently
    discarding the first 3 samples of every file.

    Samples are unweighted: NLLoc draws them with density proportional to the
    posterior, so `pdf` is carried for API compatibility but is not a weight.

    Raises ValueError if the declared sample count and the file size disagree.
    """
    with open(path, 'rb') as fh:
        buf = fh.read()

    if len(buf) < _SCAT_HEADER_BYTES:
        raise ValueError(f'{path}: shorter than the {_SCAT_HEADER_BYTES}-byte header')

    n_samples = struct.unpack('<i', buf[:4])[0]
    body = buf[_SCAT_HEADER_BYTES:]
    if n_samples < 0 or len(body) != n_samples * _SCAT_DTYPE.itemsize:
        raise ValueError(
            f'{path}: header declares {n_samples} samples but the body holds '
            f'{len(body) / _SCAT_DTYPE.itemsize:.2f}')

    return np.frombuffer(body, dtype=_SCAT_DTYPE, count=n_samples)


def scat_xyz(scat):
    """Return the (n, 3) float64 coordinate array of a structured scatter array."""
    return np.column_stack([scat['x'], scat['y'], scat['z']]).astype(np.float64)


# ---------------------------------------------------------------------------
# Iteration-directory resolution (shared with complem_figures/)
# ---------------------------------------------------------------------------

def find_iteration_dirs(ssst_root, run_name, zone):
    """Return sorted (step, dir) pairs for every loc_ssst_corr<N>/GLOBAL_<zone> folder."""
    pattern = os.path.join(ssst_root, run_name, f'Pyrenees_{zone}_SSST',
                           'loc_ssst_corr*', f'GLOBAL_{zone}')
    step_dirs = []
    for path in glob.glob(pattern):
        match = re.search(r'loc_ssst_corr(\d+)', path)
        step_dirs.append((int(match.group(1)), path))
    return sorted(step_dirs)


def final_iteration_dir(ssst_root, run_name, zone):
    """Return the highest-numbered loc_ssst_corr<N>/GLOBAL_<zone> folder, or None."""
    step_dirs = find_iteration_dirs(ssst_root, run_name, zone)
    return step_dirs[-1][1] if step_dirs else None


def sibling(hyp_path, ext):
    """Swap the .hyp extension of a per-event NLLoc output path for `ext`."""
    return hyp_path[:-len('.hyp')] + ext


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def whiten(xyz):
    """
    Centre and whiten samples by their own Sigma^(-1/2), so cov(out) = I.

    The reference Gaussian for both J and C68 is the one matched to the cloud's
    own mean and covariance — exactly the distribution NLLoc's confidence
    ellipsoid draws — so whitening reduces both metrics to their standard-normal
    form. Returns None if the covariance is singular (degenerate cloud).

    bias=True (ddof=0) is deliberate: NLLoc derives the STATISTICS CovXX..ZZ line
    — and hence the published ellipsoid — from these same scatter samples with
    that normalisation. Verified against 20 events' .hyp files, where ddof=1 left
    a constant n/(n-1) offset (0.21% at n=479) and ddof=0 leaves none. C68 must
    test the ellipsoid that was actually published.
    """
    centred = xyz - xyz.mean(axis=0)
    cov = np.cov(centred, rowvar=False, bias=True)
    eigvals, eigvecs = np.linalg.eigh(cov)
    if np.any(eigvals <= 0) or not np.all(np.isfinite(eigvals)):
        return None
    return centred @ (eigvecs * eigvals ** -0.5) @ eigvecs.T


def coverage_68(white):
    """
    Fraction of samples inside the nominal one-sigma Gaussian confidence ellipsoid.

    For whitened samples the squared Mahalanobis radius is just |w|^2, so this
    is the fraction with |w|^2 <= chi2.ppf(0.6827, 3) = 3.5267. Equals 0.6827 for
    a Gaussian PDF; above means the reported ERH/ERZ are conservative, below means
    they are over-confident.
    """
    return float(np.mean(np.sum(white ** 2, axis=1) <= _CHI2_68_3DOF))


_null_cache = {}


def gaussian_null(n, n_sim=_NULL_SIMS, seed=0):
    """
    Standard deviation of C68 over `n_sim` genuinely Gaussian clouds of size n,
    run through the identical whitening + coverage pipeline.

    Not binomial: sqrt(.68*.32/n) overestimates it (0.021 vs ~0.012 at n=479)
    because mu and Sigma are estimated from the same samples being tested.
    The draws are those of the earlier version (same seed, same order), so
    C68_sigma_n is unchanged by the removal of J.

    Cached per n — the catalog holds only ~82 distinct sample counts.
    """
    key = (n, n_sim, seed)
    if key in _null_cache:
        return _null_cache[key]

    rng = np.random.default_rng(seed + n)
    c_values = np.empty(n_sim)
    for i in range(n_sim):
        c_values[i] = coverage_68(whiten(rng.standard_normal((n, 3))))

    result = float(np.nanstd(c_values, ddof=1))
    _null_cache[key] = result
    return result


def smoothed_depth_density(depths, sigma=_ETA_SIGMA_KM, bin_km=_ETA_BIN_KM, cut=_ETA_CUT):
    """
    Depth density f of the location samples: a histogram in `bin_km` bins
    convolved with a Gaussian kernel of standard deviation `sigma`, truncated at
    `cut` sigma. Unnormalized (only ratios of f are used).

    Returns (bin centres, f).
    """
    depths = np.asarray(depths, dtype=float)
    low, high = depths.min() - cut * sigma, depths.max() + cut * sigma
    edges = np.arange(low, high + bin_km, bin_km)
    counts, _ = np.histogram(depths, edges)
    centres = 0.5 * (edges[1:] + edges[:-1])
    half = int(cut * sigma / bin_km)
    kernel = np.exp(-0.5 * (np.arange(-half, half + 1) * bin_km / sigma) ** 2)
    return centres, np.convolve(counts, kernel, mode='same').astype(float)


def secondary_peak_ratio(depths, depth, erz):
    """
    Secondary-peak ratio eta of one event (D4.2 Eq. 3.5).

    Peaks are the local maxima of `smoothed_depth_density` (rising then
    non-rising, f > 0). eta = height of the highest peak with
    |z_peak - depth| > erz, divided by the height of the highest peak; 0 when
    no peak lies outside [depth - erz, depth + erz], 1 when the highest peak
    itself does. NaN when depth or erz is missing.
    """
    if not (np.isfinite(depth) and np.isfinite(erz)) or len(depths) == 0:
        return np.nan
    centres, density = smoothed_depth_density(depths)
    step = np.diff(density)
    peaks = np.where((np.r_[0, step] > 0) & (np.r_[step, 0] <= 0) & (density > 0))[0]
    if not len(peaks):
        return np.nan
    top = density[peaks].max()
    outside = [density[q] / top for q in peaks if abs(centres[q] - depth) > erz]
    return float(max(outside)) if outside else 0.0


def _blank_metrics():
    """All-NaN metrics for an event whose cloud could not be evaluated
    (`ellipsoidVolume` comes from the CSV, not the cloud)."""
    return {col: np.nan for col in METRIC_COLUMNS if col != 'ellipsoidVolume'}


def event_metrics(scat_path, public_id, depth, erz):
    """
    Compute every per-event metric for one .scat file.

    depth, erz : reported depth (expect_z) and true_erz of the event, from the
                 result CSV — eta is measured against the reported uncertainty.

    On failure every metric is NaN; a NaN `n_scat` marks the event as
    unevaluated downstream.
    """
    blank = _blank_metrics()

    try:
        scat = read_scat(scat_path)
    except (OSError, ValueError) as exc:
        logger.warning(f'{public_id}: unreadable .scat ({exc})')
        return blank

    xyz = scat_xyz(scat)
    n_samples = len(xyz)
    eta = secondary_peak_ratio(xyz[:, 2], depth, erz)
    white = whiten(xyz)
    if white is None:
        logger.warning(f'{public_id}: singular covariance over {n_samples} samples')
        return {**blank, 'n_scat': n_samples, 'eta': eta}

    c68 = coverage_68(white)
    c68_sigma = gaussian_null(n_samples)

    return {
        'n_scat':      n_samples,
        'C68':         c68,
        'C68_sigma_n': c68_sigma,
        'Psi':         (c68 - _NOMINAL_COVERAGE) / c68_sigma if c68_sigma > 0 else np.nan,
        'eta':         eta,
    }


# ---------------------------------------------------------------------------
# Figures — shared gridding
# ---------------------------------------------------------------------------

# Whole-Pyrenees domain, matching complem_figures/error_maps.py, depth_maps.py
# and event_ranking.py.
_LAT_RANGE = (42.0, 44.0)
_LON_RANGE = (-2.25, 3.5)

_MAP_BIN_SIZE    = 0.02          # degrees, 2-D gridmap cell
_MAP_WINDOW      = 4             # cells of smoothing added on each side
_MAP_MIN_COUNT   = 10            # events below which a cell is left blank
_SLICE_WINDOW    = 8             # depth slices hold ~1/4 of the events: smooth wider
_N_DEPTH_SLICES  = 4
_VOXEL_BIN_SIZE  = (0.1, 0.1, 2.5)   # lat deg, lon deg, depth km
_VOXEL_WINDOW    = 1
_VOXEL_MIN_COUNT = 5
_N_CURVE_BINS    = 20            # equal-count bins behind each median curve
_CLIP_PCT        = (0.5, 99.5)   # x-axis clip of the 1-D panels
_REJECT_RATE_FLOOR = 5.0         # % — keeps a near-zero flag-rate axis from scaling up to noise


def windowed_stat_grid(coords, values, ranges, bin_sizes,
                       window_size=_MAP_WINDOW, stat=np.median):
    """
    Windowed per-cell statistic of `values` over a regular N-D grid.

    Each cell's statistic is taken over every sample inside the cell *plus*
    `window_size` cells of padding in each direction (clipped at the domain
    edges), which is what smooths a sparse catalog into a readable map.
    Generic in the number of dimensions: 2 for the maps, 3 for the voxels.

    Parameters
    ----------
    coords    : sequence of per-dimension coordinate arrays (all same length)
    values    : array of the quantity to reduce, aligned with `coords`
    ranges    : sequence of (low, high) per dimension
    bin_sizes : sequence of cell sizes per dimension (same units as `ranges`)
    stat      : reducer applied to each window (np.median, np.mean, ...)

    Returns
    -------
    (edges, statistic, count)
        edges     : list of per-dimension bin-edge arrays
        statistic : N-D array, NaN where the window is empty
        count     : N-D int array of samples per window

    Non-finite samples are dropped up front, so `count` is the number of
    samples actually behind the statistic.
    """
    values = np.asarray(values, dtype=float)
    coords = [np.asarray(c, dtype=float) for c in coords]

    finite = np.isfinite(values)
    for coord in coords:
        finite &= np.isfinite(coord)
    values = values[finite]
    coords = [coord[finite] for coord in coords]

    edges = []
    for (low, high), bin_size in zip(ranges, bin_sizes):
        n_bins = max(int(round((high - low) / bin_size)), 1)
        edges.append(np.linspace(low, high, n_bins + 1))

    # The window of a cell only depends on its index along one axis, so the
    # per-axis membership masks are built once and combined per cell — the
    # alternative (rebuilding them inside the cell loop) repeats the same
    # comparisons thousands of times.
    axis_masks = []
    for axis, edge in enumerate(edges):
        step = edge[1] - edge[0]
        masks = []
        for index in range(len(edge) - 1):
            low  = max(edge[index]     - window_size * step, edge[0])
            high = min(edge[index + 1] + window_size * step, edge[-1])
            masks.append((coords[axis] >= low) & (coords[axis] <= high))
        axis_masks.append(masks)

    shape = tuple(len(edge) - 1 for edge in edges)
    statistic = np.full(shape, np.nan)
    count = np.zeros(shape, dtype=int)

    for cell in itertools.product(*(range(size) for size in shape)):
        mask = axis_masks[0][cell[0]]
        for axis in range(1, len(cell)):
            mask = mask & axis_masks[axis][cell[axis]]
        window = values[mask]
        if len(window):
            statistic[cell] = stat(window)
            count[cell] = len(window)

    return edges, statistic, count


# ---------------------------------------------------------------------------
# Figures — what gets plotted
# ---------------------------------------------------------------------------

# 1-D panels: one row per metric, one column per quality indicator. Latitude and
# longitude are deliberately absent — a 1-D latitude panel marginalizes over
# longitude and hides exactly the structure the maps below are there to show.
_METRIC_ROWS = [
    ('Psi', r'$\Psi$ (standardized coverage deviation)'),
    ('eta', r'$\eta$ (secondary-peak ratio)'),
]

_PREDICTORS = [
    ('depth', 'Depth (km)',                     'linear'),
    ('RMS',   'RMS (s)',                        'log'),     # a 4912 s outlier lives here
    ('Nphs',  'Phase count',                    'linear'),
    ('Gap',   'Azimuthal gap (°)',              'linear'),
    ('Dist',  'Nearest station distance (km)',  'linear'),
]

# The inverse view: the error the catalog actually reports, against every
# indicator that might predict it — the classical four plus the two PDF metrics.
_ERROR_ROWS = [
    ('true_erh', 'ERH (km)'),
    ('true_erz', 'ERZ (km)'),
]

_ERROR_PREDICTORS = [
    ('RMS',  'RMS (s)',                'log'),
    ('Gap',  'Azimuthal gap (°)',      'linear'),
    ('Nphs', 'Phase count',            'linear'),
    ('Dist', 'Nearest station distance (km)', 'linear'),
    ('Psi',  r'$\Psi$',                'linear'),
    ('eta',  r'$\eta$',                'linear'),
]

# Held fixed in the partial correlation of every _ERROR_PREDICTORS panel.
_ERROR_CONTROL = 'Nphs'

# Map panels: the median Psi, and the rate of each flag (in %).
_MAP_METRICS = [
    {'column': 'Psi',      'stat': np.median, 'scale': 1.0,
     'label': r'median $\Psi = (C_{68}-0.6827)\,/\,\sigma_n$',
     'cmap': 'RdBu', 'vmin': -10.0, 'vmax': 10.0,
     'plotly_cmap': 'RdBu', 'plotly_reverse': False},
    {'column': 'psi_flag', 'stat': np.mean,   'scale': 100.0,
     'label': rf'flag rate (%): $\Psi < {PSI_FLAG:g}$',
     'cmap': 'magma_r', 'vmin': 0.0, 'vmax': None,
     'plotly_cmap': 'Magma', 'plotly_reverse': True},
    {'column': 'eta_flag', 'stat': np.mean,   'scale': 100.0,
     'label': rf'flag rate (%): $\eta \geq {ETA_FLAG:g}$',
     'cmap': 'magma_r', 'vmin': 0.0, 'vmax': None,
     'plotly_cmap': 'Magma', 'plotly_reverse': True},
]


def _add_flag_columns(df):
    """
    Working copy carrying the two flags as floats (NaN where the metric is),
    so the maps can average them into rates. Kept out of the CSV on purpose:
    METRIC_COLUMNS is a documented contract and export_quakeml applies the
    thresholds itself.
    """
    data = df.copy()
    data['psi_flag'] = (data['Psi'] < PSI_FLAG).astype(float).where(data['Psi'].notna())
    data['eta_flag'] = (data['eta'] >= ETA_FLAG).astype(float).where(data['eta'].notna())
    return data


def _quantile_bins(x, n_bins=_N_CURVE_BINS):
    """
    Equal-count bin assignment for x, with the bin centres.

    Quantile edges rather than equal-width ones: Nphs, Dist and RMS are all
    strongly skewed, and equal-width bins would put nearly every event in the
    first bin and one event in the last.

    Returns (bin_index, centres), or (None, None) if x cannot be split.
    """
    edges = np.unique(np.nanquantile(x, np.linspace(0, 1, n_bins + 1)))
    if len(edges) < 3:
        return None, None
    index = np.clip(np.digitize(x, edges[1:-1]), 0, len(edges) - 2)
    return index, 0.5 * (edges[:-1] + edges[1:])


def _reject_rate_ceiling(data):
    """
    Shared upper limit (%) for the eta flag-rate twin axis of the eta row.

    One cap across the whole row, so the five panels stay comparable with each
    other rather than each auto-scaling to its own range. Mirrors the
    dropna/log/clip/bin sequence of _plot_panel so the cap really bounds what
    gets drawn.
    """
    peak = 0.0
    for predictor, _, scale in _PREDICTORS:
        panel = data[[predictor, 'eta', 'eta_flag']].dropna(subset=[predictor, 'eta'])
        if scale == 'log':
            panel = panel[panel[predictor] > 0]
        if panel.empty:
            continue
        x = panel[predictor].to_numpy(dtype=float)
        x_lo, x_hi = np.nanpercentile(x, _CLIP_PCT)
        keep = (x >= x_lo) & (x <= x_hi)
        bin_index, _ = _quantile_bins(x[keep])
        if bin_index is None:
            continue
        rates = pd.Series(
            panel['eta_flag'].to_numpy(dtype=float)[keep]).groupby(bin_index).mean()
        peak = max(peak, 100 * float(rates.max()))
    return max(_REJECT_RATE_FLOOR, 1.15 * peak)


def _metric_ylim(metric, y):
    """y-axis limits for a 1-D panel: eta is bounded [0, 1]; Psi clipped to its
    central range, widened to show the flag threshold."""
    if metric == 'eta':
        return 0.0, 1.05
    low, high = np.nanpercentile(y, _CLIP_PCT)
    return float(min(low, PSI_FLAG - 2.5)), float(high)


def _plot_panel(ax, data, metric, predictor, log_x, twin_label, reject_ylim=100.0):
    """
    One metric-vs-indicator panel: density + median curve + flag reference.

    Density is a log-count hexbin (46 k events make a raw scatter a solid
    block) and the blue curve is the median with its IQR band over equal-count
    bins of the predictor. Psi row: the Gaussian null is Psi ~ 0 with unit
    spread by construction, drawn as the +/-2 band, with the flag threshold
    Psi = PSI_FLAG dashed. Eta row: the per-bin rate of eta >= ETA_FLAG on a
    right-hand axis, scaled to `reject_ylim`, shared across the row.
    """
    columns = [predictor, metric, 'eta_flag']
    panel = data[columns].dropna(subset=[predictor, metric])
    if log_x:
        panel = panel[panel[predictor] > 0]
    if panel.empty:
        ax.text(0.5, 0.5, 'no data', transform=ax.transAxes, ha='center', va='center')
        return

    # Clip the predictor tails (RMS carries a 4912 s outlier) and keep everything
    # else — density, curve, rho — on that one visible window, so the median curve
    # cannot run off the edge of the panel it summarizes.
    x_lo, x_hi = np.nanpercentile(panel[predictor], _CLIP_PCT)
    panel = panel[(panel[predictor] >= x_lo) & (panel[predictor] <= x_hi)]

    x = panel[predictor].to_numpy(dtype=float)
    y = panel[metric].to_numpy(dtype=float)
    y_lo, y_hi = _metric_ylim(metric, y)
    extent = ((np.log10(x_lo), np.log10(x_hi)) if log_x else (x_lo, x_hi)) + (y_lo, y_hi)

    ax.set_facecolor('white')       # sparse hexes are invisible on seaborn grey
    ax.hexbin(x, y, gridsize=45, bins='log', cmap='Greys', mincnt=1,
              xscale='log' if log_x else 'linear', extent=extent, zorder=1)

    if metric == 'Psi':
        ax.axhspan(-2.0, 2.0, color='crimson', alpha=0.12, lw=0, zorder=2)
        ax.axhline(PSI_FLAG, color='crimson', ls='--', lw=1.2, zorder=5)
    else:
        ax.axhline(ETA_FLAG, color='crimson', ls=':', lw=1.0, zorder=5)

    bin_index, centres = _quantile_bins(x)
    if bin_index is not None:
        binned = pd.DataFrame({
            'bin':    bin_index,
            'metric': y,
            'flag':   panel['eta_flag'].to_numpy(dtype=float),
        }).groupby('bin')

        centre = centres[binned['metric'].median().index.to_numpy()]
        ax.fill_between(centre, binned['metric'].quantile(0.25), binned['metric'].quantile(0.75),
                        color='tab:blue', alpha=0.25, lw=0, zorder=3)
        ax.plot(centre, binned['metric'].median(), color='tab:blue', lw=2, zorder=4)

        if metric == 'eta':
            twin = ax.twinx()
            twin.plot(centre, 100 * binned['flag'].mean(),
                      color='crimson', ls='--', lw=1.2, zorder=5)
            twin.set_ylim(0, reject_ylim)
            twin.grid(False)
            if twin_label:
                twin.set_ylabel(rf'flag rate (%): $\eta \geq {ETA_FLAG:g}$', color='crimson')
            else:
                twin.set_yticklabels([])

    # Exploratory screening only — a monotone association, not evidence that the
    # two quantities agree (same caveat as event_ranking.py's correlation matrix).
    rho = spearmanr(x, y).statistic
    ax.text(0.97, 0.97, f'$\\rho$ = {rho:+.2f}\nN = {len(x):,}',
            transform=ax.transAxes, ha='right', va='top', fontsize=8,
            bbox=dict(boxstyle='round,pad=0.25', facecolor='white', alpha=0.75, lw=0))

    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)


def _generate_predictor_figure(data, run_name, output_path):
    """2 metrics x 5 quality indicators, one PDF."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    sns.set_theme()
    fig, axes = plt.subplots(len(_METRIC_ROWS), len(_PREDICTORS),
                             figsize=(4.2 * len(_PREDICTORS), 3.4 * len(_METRIC_ROWS)),
                             layout='constrained', squeeze=False)

    reject_ylim = _reject_rate_ceiling(data)

    for row, (metric, ylabel) in enumerate(_METRIC_ROWS):
        for col, (predictor, xlabel, scale) in enumerate(_PREDICTORS):
            ax = axes[row][col]
            _plot_panel(ax, data, metric, predictor, scale == 'log',
                        twin_label=(col == len(_PREDICTORS) - 1),
                        reject_ylim=reject_ylim)
            if row == len(_METRIC_ROWS) - 1:
                ax.set_xlabel(xlabel)
            if col == 0:
                ax.set_ylabel(ylabel)

    fig.suptitle(f'Location-PDF quality metrics vs. classical quality indicators — {run_name}\n'
                 r'grey = event density (log counts) · blue = median + IQR over equal-count bins · '
                 rf'red: $\Psi$ row ±2 null band and flag at {PSI_FLAG:g}; '
                 rf'$\eta$ row flag rate ($\eta \geq {ETA_FLAG:g}$, right axis)',
                 fontweight='bold')
    plt.savefig(output_path)
    plt.close(fig)


def _partial_spearman(x, y, control):
    """
    Spearman rho between x and y with `control` held fixed.

    Rank all three (ties averaged, as spearmanr does), regress the ranks of x
    and of y on the ranks of the control, and correlate the residuals.

    It exists because the marginal rho of RMS against ERH is +0.00 while the
    Nphs-controlled one is +0.62: RMS grows with the phase count and ERH falls
    with it, and over this catalog the two effects cancel almost exactly. A
    panel reporting the marginal number alone would read as "RMS says nothing
    about the location error", which is the opposite of what the data holds.
    """
    ranks = np.column_stack([rankdata(x), rankdata(y), rankdata(control)])
    design = np.column_stack([np.ones(len(ranks)), ranks[:, 2]])
    fitted = design @ np.linalg.lstsq(design, ranks[:, :2], rcond=None)[0]
    return float(np.corrcoef(ranks[:, :2] - fitted, rowvar=False)[0, 1])


def _error_ylim(values):
    """Log y-range of one error row, clipped to the _CLIP_PCT tails.

    Taken once over the whole column and shared by every panel of the row: the
    point of the row is to compare indicators against each other, which per-panel
    autoscaling would quietly defeat.
    """
    positive = values[np.isfinite(values) & (values > 0)]
    low, high = np.nanpercentile(positive, _CLIP_PCT)
    return float(low), float(high)


def _plot_error_panel(ax, data, error_col, predictor, log_x, y_lim):
    """
    One published-error-vs-indicator panel: density + median curve + rho box.

    Same grammar as _plot_panel — log-count hexbin, blue median with its IQR
    band over equal-count bins of the predictor — with two differences: the
    y-axis is logarithmic (ERH spans 0.05-64 km) and there is no red null
    overlay, because a published error has no Gaussian null to be compared to.

    The annotation carries the marginal rho *and* the Nphs-controlled one; see
    _partial_spearman for why the marginal value alone can be actively
    misleading. Both are exploratory screening — a monotone association, not
    evidence that the two quantities agree.
    """
    # dict.fromkeys: on the Nphs panel the predictor IS the control, and selecting
    # it twice gives a frame with duplicate labels that cannot be masked.
    columns = list(dict.fromkeys([predictor, error_col, _ERROR_CONTROL]))
    panel = data[columns].dropna(subset=[predictor, error_col])
    panel = panel[panel[error_col] > 0]          # log y; the errors are positive anyway
    if log_x:
        panel = panel[panel[predictor] > 0]
    if panel.empty:
        ax.text(0.5, 0.5, 'no data', transform=ax.transAxes, ha='center', va='center')
        return

    x_lo, x_hi = np.nanpercentile(panel[predictor], _CLIP_PCT)
    panel = panel[(panel[predictor] >= x_lo) & (panel[predictor] <= x_hi)]

    x = panel[predictor].to_numpy(dtype=float)
    y = panel[error_col].to_numpy(dtype=float)
    y_lo, y_hi = y_lim
    extent = (((np.log10(x_lo), np.log10(x_hi)) if log_x else (x_lo, x_hi))
              + (np.log10(y_lo), np.log10(y_hi)))

    ax.set_facecolor('white')       # sparse hexes are invisible on seaborn grey
    ax.hexbin(x, y, gridsize=45, bins='log', cmap='Greys', mincnt=1,
              xscale='log' if log_x else 'linear', yscale='log',
              extent=extent, zorder=1)

    bin_index, centres = _quantile_bins(x)
    if bin_index is not None:
        binned = pd.DataFrame({'bin': bin_index, 'error': y}).groupby('bin')['error']
        centre = centres[binned.median().index.to_numpy()]
        ax.fill_between(centre, binned.quantile(0.25), binned.quantile(0.75),
                        color='tab:blue', alpha=0.25, lw=0, zorder=3)
        ax.plot(centre, binned.median(), color='tab:blue', lw=2, zorder=4)

    lines = [f'$\\rho$ = {spearmanr(x, y).statistic:+.2f}']
    if predictor != _ERROR_CONTROL:     # a predictor cannot be controlled for itself
        control = panel[_ERROR_CONTROL].to_numpy(dtype=float)
        finite = np.isfinite(control)
        if finite.sum() > 2:
            rho_partial = _partial_spearman(x[finite], y[finite], control[finite])
            lines.append(f'$\\rho\\,|\\,${_ERROR_CONTROL} = {rho_partial:+.2f}')
    lines.append(f'N = {len(x):,}')
    ax.text(0.97, 0.97, '\n'.join(lines), transform=ax.transAxes,
            ha='right', va='top', fontsize=8,
            bbox=dict(boxstyle='round,pad=0.25', facecolor='white', alpha=0.75, lw=0))

    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)


def _plot_error_box_panel(ax, data, error_col, y_lim):
    """
    The flag column of the error figure: reported error of the events kept
    versus those flagged by Psi < PSI_FLAG or eta >= ETA_FLAG (the
    `pyr:usable` rule of export_quakeml, events without metrics left out).

    Binary and unbalanced, so two boxes with their medians and counts show the
    effect better than a hexbin and a rho. Outliers are hidden — the whiskers
    already reach the row's clipped y-range.
    """
    panel = data[[error_col, 'psi_flag', 'eta_flag']].dropna()
    panel = panel[panel[error_col] > 0]
    flagged = (panel['psi_flag'] > 0) | (panel['eta_flag'] > 0)
    groups = [panel.loc[~flagged, error_col].to_numpy(dtype=float),
              panel.loc[flagged, error_col].to_numpy(dtype=float)]

    ax.set_facecolor('white')
    if not all(len(group) for group in groups):
        ax.text(0.5, 0.5, 'no data', transform=ax.transAxes, ha='center', va='center')
        return

    boxes = ax.boxplot(groups, positions=[0, 1], widths=0.5, showfliers=False,
                       patch_artist=True, medianprops=dict(color='black', lw=1.5),
                       zorder=3)
    for patch, colour in zip(boxes['boxes'], ('tab:blue', 'crimson')):
        patch.set_facecolor(colour)
        patch.set_alpha(0.45)

    for position, group in zip((0, 1), groups):
        ax.text(position + 0.3, np.median(group), f'{np.median(group):.2f} km',
                ha='left', va='center', fontsize=8)

    ax.set_yscale('log')
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f'kept\nN = {len(groups[0]):,}',
                        f'flagged\nN = {len(groups[1]):,}'])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(*y_lim)


def _generate_error_figure(data, run_name, output_path):
    """2 reported-error rows x (6 indicators + the flag split), one PDF."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    sns.set_theme()
    n_cols = len(_ERROR_PREDICTORS) + 1      # + the flag box panel
    fig, axes = plt.subplots(len(_ERROR_ROWS), n_cols,
                             figsize=(4.2 * n_cols, 3.6 * len(_ERROR_ROWS)),
                             layout='constrained', squeeze=False)

    for row, (error_col, ylabel) in enumerate(_ERROR_ROWS):
        last_row = row == len(_ERROR_ROWS) - 1
        y_lim = _error_ylim(data[error_col].to_numpy(dtype=float))

        for col, (predictor, xlabel, scale) in enumerate(_ERROR_PREDICTORS):
            ax = axes[row][col]
            _plot_error_panel(ax, data, error_col, predictor, scale == 'log', y_lim)
            if last_row:
                ax.set_xlabel(xlabel)
            if col == 0:
                ax.set_ylabel(ylabel)

        _plot_error_box_panel(axes[row][-1], data, error_col, y_lim)
        if last_row:
            axes[row][-1].set_xlabel(rf'$\Psi < {PSI_FLAG:g}$ or $\eta \geq {ETA_FLAG:g}$')

    fig.suptitle(f'Reported location error vs. quality indicators and PDF metrics — {run_name}\n'
                 r'grey = event density (log counts) · blue = median + IQR over equal-count bins · '
                 r'$\rho$ = Spearman, $\rho\,|\,$Nphs = the same with the phase count held fixed '
                 '(log error axis, shared across each row)',
                 fontweight='bold')
    plt.savefig(output_path)
    plt.close(fig)


def _draw_map_panel(ax, edges, statistic, count, spec, vmax, events, title, relief=False):
    """One lon/lat panel of a windowed statistic, optionally on the shaded relief; returns the QuadMesh."""
    masked = np.ma.masked_where(count < _MAP_MIN_COUNT, statistic)
    ax.set_facecolor('white')       # blanked cells read as white, not seaborn grey
    if relief:
        ax.set_xlim(*_LON_RANGE)
        ax.set_ylim(*_LAT_RANGE)
        draw_relief(ax, verbose=False)
    mesh = ax.pcolormesh(edges[1], edges[0], masked, cmap=spec['cmap'],
                         shading='auto', vmin=spec['vmin'], vmax=vmax)
    ax.scatter(events['longitude'], events['latitude'],
               s=0.3, color='black', linewidth=0, alpha=0.35, zorder=2)
    ax.set_xlim(*_LON_RANGE)
    ax.set_ylim(*_LAT_RANGE)
    ax.set_title(title, fontsize=10)
    return mesh


def _map_vmax(spec, statistic, count):
    """Colour-scale top: the spec's own, or the largest displayed cell."""
    if spec['vmax'] is not None:
        return spec['vmax']
    shown = statistic[count >= _MAP_MIN_COUNT]
    top = np.nanmax(shown) if shown.size and np.any(np.isfinite(shown)) else None
    return float(top) if top else 1.0


def _map_grid(data, spec, window_size):
    """Windowed lon/lat grid of one map metric over `data`."""
    return windowed_stat_grid(
        [data['latitude'], data['longitude']],
        data[spec['column']].astype(float) * spec['scale'],
        [_LAT_RANGE, _LON_RANGE], [_MAP_BIN_SIZE, _MAP_BIN_SIZE],
        window_size=window_size, stat=spec['stat'],
    )


def _generate_gridmap_figure(data, run_name, output_path, relief=False):
    """Whole-depth lon/lat map of the three map metrics, one row each."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    sns.set_theme()
    fig, axes = plt.subplots(len(_MAP_METRICS), 1, figsize=(12, 5 * len(_MAP_METRICS)),
                             layout='constrained', squeeze=False)

    for row, spec in enumerate(_MAP_METRICS):
        ax = axes[row][0]
        edges, statistic, count = _map_grid(data, spec, _MAP_WINDOW)
        vmax = _map_vmax(spec, statistic, count)
        mesh = _draw_map_panel(ax, edges, statistic, count, spec, vmax, data, spec['label'], relief)
        fig.colorbar(mesh, ax=ax, label=spec['label'], shrink=0.85, pad=0.02)
        ax.set_xlabel('Longitude')
        ax.set_ylabel('Latitude')

    fig.suptitle(f'Location-PDF quality metrics across the Pyrenees — {run_name}\n'
                 f'windowed median / rate over {_MAP_BIN_SIZE}° cells '
                 f'(±{_MAP_WINDOW} cells), cells with < {_MAP_MIN_COUNT} events blank',
                 fontweight='bold')
    plt.savefig(output_path)
    plt.close(fig)


def _depth_slices(depths, n_slices=_N_DEPTH_SLICES):
    """Depth-quartile edges, so the slicing adapts to whatever catalog is passed."""
    return np.unique(np.nanquantile(depths, np.linspace(0, 1, n_slices + 1)))


def _generate_depth_slice_figure(data, run_name, output_path, relief=False):
    """The same three maps, one column per depth slice, colour scale shared per row."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    edges_z = _depth_slices(data['depth'])
    slices = []
    for low, high in zip(edges_z[:-1], edges_z[1:]):
        in_slice = (data['depth'] >= low) & (data['depth'] <= high)
        slices.append((f'{low:.1f} – {high:.1f} km', data[in_slice]))

    sns.set_theme()
    fig, axes = plt.subplots(len(_MAP_METRICS), len(slices),
                             figsize=(5.5 * len(slices), 4.2 * len(_MAP_METRICS)),
                             layout='constrained', squeeze=False)

    for row, spec in enumerate(_MAP_METRICS):
        grids = [_map_grid(subset, spec, _SLICE_WINDOW) for _, subset in slices]
        # One scale per row, taken over every slice: otherwise each panel gets its
        # own top value and the slices stop being comparable, which is the point.
        vmax = max(_map_vmax(spec, statistic, count) for _, statistic, count in grids)
        mesh = None
        for col, ((label, subset), (grid_edges, statistic, count)) in enumerate(zip(slices, grids)):
            ax = axes[row][col]
            title = f'{label} — N = {len(subset):,}' if row == 0 else ''
            mesh = _draw_map_panel(ax, grid_edges, statistic, count, spec, vmax, subset, title, relief)
            if row == len(_MAP_METRICS) - 1:
                ax.set_xlabel('Longitude')
            if col == 0:
                ax.set_ylabel('Latitude')
        fig.colorbar(mesh, ax=axes[row], label=spec['label'], shrink=0.85, pad=0.02)

    fig.suptitle(f'Location-PDF quality metrics by depth slice (depth quartiles) — {run_name}\n'
                 f'windowed median over {_MAP_BIN_SIZE}° cells (±{_SLICE_WINDOW} cells), '
                 f'colour scale shared across the slices of a row',
                 fontweight='bold')
    plt.savefig(output_path)
    plt.close(fig)


def _generate_voxel_html(data, spec, run_name, output_path):
    """Interactive lat/lon/depth voxel view of one metric (Plotly, self-contained)."""
    import plotly.graph_objects as go

    depth_range = (float(np.floor(np.nanpercentile(data['depth'], _CLIP_PCT[0]))),
                   float(np.ceil(np.nanpercentile(data['depth'], _CLIP_PCT[1]))))
    edges, statistic, count = windowed_stat_grid(
        [data['latitude'], data['longitude'], data['depth']],
        data[spec['column']].astype(float) * spec['scale'],
        [_LAT_RANGE, _LON_RANGE, depth_range], _VOXEL_BIN_SIZE,
        window_size=_VOXEL_WINDOW, stat=spec['stat'],
    )

    centres = [0.5 * (edge[:-1] + edge[1:]) for edge in edges]
    lat_i, lon_i, depth_i = np.nonzero(count >= _VOXEL_MIN_COUNT)
    values = statistic[lat_i, lon_i, depth_i]
    counts = count[lat_i, lon_i, depth_i]

    vmax = spec['vmax'] if spec['vmax'] is not None else float(np.nanmax(values))
    figure = go.Figure(go.Scatter3d(
        x=centres[1][lon_i], y=centres[0][lat_i], z=centres[2][depth_i],
        mode='markers',
        marker=dict(
            size=4 + 8 * np.sqrt(counts / counts.max()),
            color=values, colorscale=spec['plotly_cmap'], reversescale=spec['plotly_reverse'],
            cmin=spec['vmin'], cmax=vmax, opacity=0.6,
            colorbar=dict(title=spec['column']),
        ),
        customdata=np.column_stack([values, counts]),
        hovertemplate=('lon %{x:.2f}° · lat %{y:.2f}° · depth %{z:.1f} km<br>'
                       f"{spec['column']} " '%{customdata[0]:.3f} · %{customdata[1]} events'
                       '<extra></extra>'),
    ))
    figure.update_layout(
        title=dict(text=(f'{spec["label"]} in 3-D — {run_name}<br>'
                         f'<sub>{_VOXEL_BIN_SIZE[0]}° × {_VOXEL_BIN_SIZE[1]}° × '
                         f'{_VOXEL_BIN_SIZE[2]} km cells (±{_VOXEL_WINDOW} cell window), '
                         f'≥ {_VOXEL_MIN_COUNT} events, marker size ∝ √count</sub>')),
        scene=dict(
            xaxis_title='Longitude (°)',
            yaxis_title='Latitude (°)',
            zaxis=dict(title='Depth (km)', autorange='reversed'),
            aspectmode='manual', aspectratio=dict(x=2.0, y=1.0, z=0.6),
        ),
    )
    figure.write_html(output_path, include_plotlyjs=True)


def generate_figures(df, run_name, figure_dir=None, relief=True):
    """
    Save every diagnostic figure of the annotated catalog.

    Parameters
    ----------
    df         : pd.DataFrame — the catalog as written by compute_metrics
    run_name   : str          — campaign name, used in titles and filenames
    figure_dir : str          — output folder (default complem_figures/pdf_metrics/)

    Returns
    -------
    list of the paths written. Takes ~30 s for ~46 k events.
    """
    figure_dir = figure_dir or _DEFAULT_FIG_DIR
    os.makedirs(figure_dir, exist_ok=True)
    data = _add_flag_columns(df)

    outputs = []
    for name, builder in (('metrics_vs_quality', _generate_predictor_figure),
                          ('error_vs_quality',   _generate_error_figure),
                          ('gridmap',            partial(_generate_gridmap_figure, relief=relief)),
                          ('gridmap_depth',      partial(_generate_depth_slice_figure, relief=relief))):
        path = os.path.join(figure_dir, f'{run_name}_{name}.pdf')
        builder(data, run_name, path)
        outputs.append(path)

    for spec in _MAP_METRICS:
        path = os.path.join(figure_dir, f'{run_name}_voxels_{spec["column"]}.html')
        _generate_voxel_html(data, spec, run_name, path)
        outputs.append(path)

    for path in outputs:
        logger.info(f'Figure           : {path!r}')
    print(f'Figures saved @ {figure_dir} ({len(outputs)} files)')
    return outputs


# ---------------------------------------------------------------------------
# Catalog-scale plumbing
# ---------------------------------------------------------------------------

def build_scat_index(ssst_root, run_name, zones):
    """
    Map (zone_source, publicId) -> .scat path over every zone's final iteration.

    The .scat/.hyp filenames carry the *input* event time, not the publicId, and
    the relocated origin time differs from it — so the join key has to come from
    the PUBLIC_ID line (line 2) of each .hyp. Read in bulk here rather than
    grepping per event, which is what plot_pdf_cloud.py does for its single-event
    case and would be hopeless across ~46 k events.
    """
    index = {}
    for zone in zones:
        iter_dir = final_iteration_dir(ssst_root, run_name, zone)
        if iter_dir is None:
            logger.warning(f'zone {zone}: no loc_ssst_corr* directory found')
            continue

        source = os.path.basename(iter_dir)      # GLOBAL_<zone>, matching the CSV
        n_zone = 0
        for hyp_path in glob.glob(os.path.join(iter_dir, '*.hyp')):
            if '.sum.' in os.path.basename(hyp_path):
                continue                         # concatenated summary, no .scat
            with open(hyp_path) as fh:
                fh.readline()                    # NLLOC ... line
                second = fh.readline()
            if not second.startswith('PUBLIC_ID'):
                continue
            scat_path = sibling(hyp_path, '.scat')
            if os.path.exists(scat_path):
                index[(source, second.split()[1])] = scat_path
                n_zone += 1
        logger.info(f'zone {zone}: indexed {n_zone} scatter clouds from {iter_dir!r}')

    return index


def compute_metrics(params):
    """
    Append the PDF-quality columns to a merged result CSV.

    Metrics are computed only for each event's winning zone: `source` already
    records which zone survived the lowest-pdfVolume dedup, so joining on
    (source, publicId) skips the ~7 600 losing solutions.

    Returns dict with keys: output, log, n_events, n_missing.
    """
    log_path = _setup_logger(params.log_dir or _DEFAULT_LOG_DIR)
    logger.info(f'Result CSV : {params.result_csv!r}')
    logger.info(f'Run name   : {params.run_name}')

    df = pd.read_csv(params.result_csv, skipinitialspace=True)
    df = df.drop(columns=[c for c in set(METRIC_COLUMNS + LEGACY_COLUMNS) if c in df.columns])

    df['ellipsoidVolume'] = (4 / 3 * np.pi * df['EllipsoidLen1']
                             * df['EllipsoidLen2'] * df['EllipsoidLen3'])

    index = build_scat_index(params.ssst_root, params.run_name, params.zones)
    logger.info(f'Indexed {len(index)} scatter clouds across {len(params.zones)} zones')
    print(f'Indexed {len(index)} scatter clouds')
    if not index:      # wrong run name: writing would blank the CSV's metrics
        raise FileNotFoundError(f'no scatter cloud for run {params.run_name!r} under '
                                f'{params.ssst_root} - {params.result_csv} left unchanged')

    # eta is measured against the reported depth and its uncertainty: the
    # expectation (expect_z, = depth since SAVE_NLLOC_EXPECTATION) and true_erz
    depth_col = 'expect_z' if 'expect_z' in df.columns else 'depth'
    records, missing = [], []
    for position, (public_id, source, depth, erz) in enumerate(
            zip(df['publicId'], df['source'], df[depth_col], df['true_erz']), 1):
        scat_path = index.get((source, public_id))
        if scat_path is None:
            missing.append(public_id)
            records.append(_blank_metrics())
        else:
            records.append(event_metrics(scat_path, public_id, float(depth), float(erz)))
        if position % 5000 == 0:
            print(f'  {position}/{len(df)} events')

    metrics = pd.DataFrame.from_records(records, index=df.index)
    for column in METRIC_COLUMNS:
        if column != 'ellipsoidVolume':
            df[column] = metrics[column]
    df['n_scat'] = df['n_scat'].astype('Int64')      # nullable: NaN where no .scat

    output_path = params.output or params.result_csv
    parent = os.path.dirname(output_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    tmp_path = f'{output_path}.tmp'
    df.to_csv(tmp_path, index=False)
    os.replace(tmp_path, output_path)

    logger.info(f'Events            : {len(df)}')
    logger.info(f'Without a .scat   : {len(missing)}')
    logger.info(f'Psi < {PSI_FLAG:g}        : {int((df["Psi"] < PSI_FLAG).sum())}')
    logger.info(f'eta >= {ETA_FLAG:g}      : {int((df["eta"] >= ETA_FLAG).sum())}')
    for public_id in missing[:50]:
        logger.info(f'  MISSING {public_id}')
    logger.info(f'Output            : {output_path!r}')

    print(f'Metrics saved @ {output_path} ({len(df)} events, {len(missing)} without a .scat)')

    # Non-fatal, exactly like this whole step is inside run_SSST.py: the annotated
    # CSV is already on disk, so a plotting failure must not make it look lost.
    figures = []
    if params.figures:
        try:
            figures = generate_figures(df, params.run_name, params.figure_dir, params.dem)
        except Exception as exc:
            logger.warning(f'figures failed ({exc.__class__.__name__}: {exc})')
            print(f'Figures failed ({exc.__class__.__name__}: {exc})\n'
                  f'  {output_path} is complete; rerun with:\n'
                  f'    python NLL_run/pdf_metrics.py --run-name {params.run_name}')

    return {
        'output':    output_path,
        'log':       log_path,
        'n_events':  len(df),
        'n_missing': len(missing),
        'figures':   figures,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _str2bool(value):
    if value.lower() in ('true', '1', 'yes'):
        return True
    if value.lower() in ('false', '0', 'no'):
        return False
    raise argparse.ArgumentTypeError(f"expected true/false, got '{value}'")


def main():
    parser = argparse.ArgumentParser(
        description='Append location-PDF quality metrics (C68, Psi, eta) '
                    'to a merged NLLoc result CSV, and save their diagnostic figures.')
    parser.add_argument('--run-name', default='ssst_run2',
                        help='SSST campaign name (default: ssst_run2)')
    parser.add_argument('--result-csv',
                        default=os.path.join(_PROJECT_ROOT, 'RESULT', 'SSST_result.csv'),
                        help='Merged catalog to annotate (default: RESULT/SSST_result.csv)')
    parser.add_argument('--ssst-root', default=os.path.join(_PROJECT_ROOT, 'run', 'ssst_loc'),
                        help='Root holding <run-name>/Pyrenees_<zone>_SSST/... (default: run/ssst_loc)')
    parser.add_argument('--zones', nargs='+', default=['1', '2', '3', '4', '5', '6'],
                        help='Zone keys to index (default: 1 2 3 4 5 6)')
    parser.add_argument('--output', default=None,
                        help='Output CSV path (default: rewrite --result-csv in place)')
    parser.add_argument('--log-dir', default=None,
                        help='Log directory (default: NLL_run/console_output/)')
    parser.add_argument('--figures', type=_str2bool, default=True,
                        help='Save the diagnostic figures (default: true)')
    parser.add_argument('--figure-dir', default=None,
                        help='Figure directory (default: complem_figures/pdf_metrics/)')
    parser.add_argument('--no-dem', action='store_true',
                        help='No shaded relief under the two map figures')
    args = parser.parse_args()

    compute_metrics(PdfMetricsParams(
        result_csv = args.result_csv,
        ssst_root  = args.ssst_root,
        run_name   = args.run_name,
        zones      = args.zones,
        output     = args.output,
        log_dir    = args.log_dir,
        figures    = args.figures,
        figure_dir = args.figure_dir,
        dem        = not args.no_dem,
    ))


if __name__ == '__main__':
    main()

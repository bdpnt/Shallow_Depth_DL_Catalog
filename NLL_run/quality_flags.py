"""
quality_flags.py
============================
The quality-flag thresholds of the catalog, in one place.

`NLL_run/pdf_metrics.py` computes Psi and eta, `NLL_run/export_quakeml.py`
sets `pyr:usable` from them and from the RMS, and the
figure scripts reproduce that rule; all import these constants. The module itself has no dependency, but
`import NLL_run.quality_flags` runs NLL_run/__init__.py, which imports the
whole package (obspy included): a script of an environment without obspy
(pygmt_env) must load this file by path, as complem_figures/cross_section.py does.
Definitions: D4.2 (v3), Sect. 3.2, Eqs. 3.4-3.5.

  Psi = (C68 - 0.6827) / C68_sigma_n   flagged when Psi < PSI_FLAG
  eta = secondary-peak ratio           flagged when eta >= ETA_FLAG
  RMS = travel-time residual RMS (s)   flagged when RMS > RMS_FLAG

Psi and eta only describe the shape of the location PDF: an event whose picks do
not fit any location (e.g. picks of several earthquakes under one event) can pass
both, hence the RMS limit.

A NaN metric is not flagged (an event without metrics is caught separately,
as `no_pdf_metrics`).
"""

PSI_FLAG = -2.0   # null sigmas below the nominal 0.6827 coverage
ETA_FLAG = 0.10   # height of the highest peak outside +/- ERZ, relative to the highest peak
RMS_FLAG = 1.0    # s, at the published hypocentre


def is_flagged(psi, eta, rms):
    """True when Psi < PSI_FLAG, eta >= ETA_FLAG or RMS > RMS_FLAG (NaN never
    flags). Works on scalars and on numpy / pandas arrays alike."""
    return (psi < PSI_FLAG) | (eta >= ETA_FLAG) | (rms > RMS_FLAG)

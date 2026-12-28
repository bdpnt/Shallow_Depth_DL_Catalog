---
paths:
  - "RESULT/**"
  - "NLL_run/**"
  - "run_NLL.py"
  - "run_SSST.py"
  - "final_steps.py"
  - "complem_figures/**"
---

# Result CSV formats (NLL output, location-PDF quality columns)

### NLL output
- Per-zone CSV summary: `run/nll_loc/GLOBAL_<N>/GLOBAL_<N>.obs.sum.grid0.loc.csv` — relocated hypocenter parameters including `publicId` (links back to the input `.obs` event), `pdfVolume` (location PDF volume; smaller = tighter), the confidence-ellipsoid axes, etc.
- Merged result: `RESULT/NLL_result.csv` — deduplicated across all 6 zones; horizontal/vertical uncertainties `true_erh` / `true_erz` are derived from the 3-D confidence ellipsoid, rescaled to DOF-appropriate one-sigma (p = 0.6827) confidence factors (not axis-aligned `errH`/`errZ` projections, and not NLL's raw 3-DOF ellipsoid scaling): `true_erz` is a 1-DOF marginal standard deviation, `true_erh` is a 2-DOF horizontal error ellipse reduced via the geometric mean of its semi-axes
- Does **not** contain magnitude or full pick metadata → rematching to `obs/GLOBAL.obs` via `publicId` is necessary
- `ellipsoidVolume` = 4/3·π·Len1·Len2·Len3, written alongside `true_erh`/`true_erz` for direct comparison against `pdfVolume`
- `latitude` / `longitude` / `depth` are the **PDF expectation** and equal `expect_lat` / `expect_lon` / `expect_z` exactly — NLLoc runs with `SAVE_NLLOC_EXPECTATION`, so `RMS`, `Gap`, `Dist` and the origin time in `date-time` are its own re-evaluation at that point (see §4). This is what puts the published location and the published error on the same point
- `maxlike_latitude` / `maxlike_longitude` / `maxlike_depth` / `maxlike_ot_sec` — the maximum-likelihood hypocenter, added by `merge_regional_results.py` from the `MAXIMUM_LIKELIHOOD` line of the summary `.hyp` sitting beside each zone CSV (the CSV itself never carries it). `maxlike_ot_sec` is **seconds within the minute only** — NLLoc discards the ML hour/minute before writing — so the full timestamp has to be rebuilt against the expectation origin and snapped to the nearest minute; the two solutions do straddle minute boundaries. The merge **raises** if a zone's `.hyp` is missing or holds no such line, since that means the run was not made in expectation mode; a single event without it gets NaN and a logged warning

### Location-PDF quality columns (`RESULT/SSST_result.csv` only)
Added by `NLL_run/pdf_metrics.py` from the `.scat` scatter clouds.
- `C68` — posterior mass inside the nominal one-sigma ellipsoid (`chi2.ppf(0.6827, 3) = 3.5267`, not `chi2.ppf(0.68, 3)`): `> 0.6827` conservative, `< 0.6827` over-confident.
- `C68_sigma_n` — per-event n-matched Gaussian null scatter of `C68` (not binomial: μ/Σ are fitted on the samples being tested).
- `Psi` — **standardized coverage deviation** `(C68 − 0.6827) / C68_sigma_n`; flagged when `< −2`. ⚠ A CSV written before the final campaign has an `exp(−J)` (negentropy) under the same name `Psi` — rerunning `pdf_metrics.py` replaces it.
- `eta` — **secondary-peak ratio**: highest peak of the smoothed depth density (0.05 km bins, Gaussian σ 0.5 km cut at 4σ) outside `expect_z ± true_erz`, over the highest peak; 0 none outside, 1 the most likely depth itself outside; flagged when `≥ 0.10`.
- Removed (final campaign): `J`, the old `Psi = exp(−J)`, `J_null_p95`, `dip_stat`, `dip_pval`, `dip_sep_km`, `dip_reject`. `pdf_metrics.LEGACY_COLUMNS` drops them on a re-run.
- `n_scat` — sample count backing every metric above.
- These measure **consistency, not accuracy** — velocity-model bias is invisible to all of them.

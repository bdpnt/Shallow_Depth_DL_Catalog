---
paths:
  - "run_SSST.py"
  - "NLL_run/run_ssst.py"
  - "NLL_run/generate_ssst_runfiles.py"
  - "NLL_run/reformate_obs.py"
  - "NLL_run/pdf_metrics.py"
  - "NLL_run/keep_awake.py"
  - "run/ssst/**"
  - "complem_figures/ssst_evolution.py"
  - "complem_figures/plot_pdf_cloud*.py"
---

# Stage 6 — SSST Relocation

**Counts** are those of the final run (`ssst_run2`, 28–30 December 2026) unless a date or another run is given: 79 411 events out of stage 2, 75 925 after stage 3's area filter and de-duplication, 57 849 events / 1 339 727 picks in `GLOBAL.obs` before the 80 km cut (542 971 picks removed by it), 51 692 events after NLL, 47 126 after SSST.

### 6. SSST Relocation
Final stage, run after `add_temp_picks.py`: relocates `obs/NLL_result_augmented.obs` with iterative Source-Specific Station Terms (NonLinLoc `Loc2ssst`). Zones run **strictly sequentially** (memory-bound), everything inside a zone in parallel (`NLLOC_CORES` NLLoc chunks / `LOC2SSST_CORES` Loc2ssst instances).

- **`RUN_NAME = 'ssst_run2'`** since 2026-12-22, for the final campaign; the October 2026 run is `ssst_run1` (pass `--run-name ssst_run1` to the figure scripts to read it). ⚠ Never reuse a name with a shorter `CHAR_DISTS`: nothing clears the old `loc_ssst_corr<i>/`, and `pdf_metrics.py` / `event_ranking.py` take the highest one as final.
- **`run_SSST.py`** — orchestrator; campaign configuration (RUN_NAME, CHAR_DISTS, VPVS, core counts, LSPHSTAT) at the top of the file; CLI `--zones`, `--iteration-start`, `--iteration-stop` (partial campaigns/resume), `--keep-grid` (keep each finished zone's final grid set), `--rebuild-grids` (rebuild the initial P/S grids even when present), `--decaff` (allow sleep, §4), `--bulletin` (input instead of `obs/NLL_result_augmented.obs`), `--test-dir DIR` (**test mode**: every write — zone bulletin, GTSRCE, control files, nlloc_obs, grids, locations, merged CSV/obs, PDF-metric figures, logs — goes to the same relative paths under DIR, which must lie outside the repository; only the zones of the call are merged; the repository is only read). `CHAR_DISTS = [9999, 50, 15, 5]` since the final campaign (the 15 Oct 2026 run had a fifth iteration at 1 km, so its final pass is `loc_ssst_corr5`; a new run's is `loc_ssst_corr4`). Per zone: cuts `obs/GLOBAL_<N>_SSST.obs` + `stations/GTSRCE_SSST_<N>.txt`, derives `run/ssst/run_<N>_NLL.in` (NLLoc) and `run/ssst/run_<N>_SSST.in` (Loc2ssst) from `run/nll/run_<N>_DELAYS.in` (`NLL_run/generate_ssst_runfiles.py`), splits the bulletin into per-event files in `obs/nlloc_obs/GLOBAL_<N>/` (`NLL_run/reformate_obs.py`, which first deletes any `.nlloc_obs` left by an earlier run — NLLoc locates every file in the folder), builds P+S grids in `run/ssst_model|ssst_time` (VpVs −9.99, real S grids), and runs the iteration loop (`NLL_run/run_ssst.py`: len(CHAR_DISTS) SSST iterations + final NLLoc-only relocation, outputs under `run/ssst_loc/<RUN_NAME>/`).
- Per-event files are named `Pyrenees_<N>.<YYYYMMDD>.<HHMMSS>_<publicId>.grid0.loc.*` (`FILENAME_PUBLIC_ID`, since 2026-12-27): the time is that of the first pick, truncated to the second, and does not identify an event on its own. In `ssst_run1`, whose names stop at the second, 5 events lost their `.hyp`/`.scat` this way (no Ψ/η, no contribution to the corrections)
- After all zones: merges the final-iteration CSVs → `RESULT/SSST_result.csv` (dedup by lowest `pdfVolume`), rematches against `obs/NLL_result_augmented.obs` via `publicId` → `obs/SSST_result.obs` (same modules as the NLL stage). 51 692 → **47 126 events**; of the 4 566 lost, 4 523 have fewer than the `LSPHSTAT NRdgsMin = 6` phases (NLL needs 4) and 43 were moved outside every zone by the NLL stage.
- `LSPHSTAT [0.15, 6, 200.0, 0.3, 0.5, 10.0]` (RMS ≤ 0.15 s, ≥ 6 phases, gap ≤ 200°, P/S residual ≤ 0.3/0.5 s, Len3 ≤ 10 km) selects which events *teach* the corrections — deliberately stricter than what *receives* them. `NRdgsMin` doubles as the NLLoc min-phases threshold, read back from the generated control file so the two cannot diverge.
- The SSST control files are **derived from `run/nll/run_<N>_DELAYS.in`** (the first-pass file, so the NLL static `LOCDELAY`s are deliberately not inherited — iteration 0 at L = 9999 recomputes that same quantity). `LSGRID`/`LSOUTGRID` are re-gridded to a coarse **1 km** spacing (horizontal extent of `LOCGRID`, 40 depth nodes from −3 to 36 km): Loc2ssst holds two full buffers in RAM per instance.
- **Disk, not RAM, is what the iterations accumulate** (every NLLoc/Loc2ssst is a subprocess, its RAM is returned on exit). Each iteration writes a full `ssst_corr<i>/` grid set, so `run_ssst.py` retires the set an iteration read (`run/ssst_time/Pyrenees_<N>/` at 0, `ssst_corr<i-1>/` after) as soon as its Loc2ssst succeeded, moving the uncorrected stations' grids forward instead of copying them: **at most two grid sets on disk**, against initial + 5 before. ⚠ A corrected set is **twice** the size of the initial one (Loc2ssst writes a `.ssst.buf` beside each `.time.buf`): zone 2 needs ~150 GB for its two sets, and the 29 Dec run filled the disk there and stopped. A run stopped inside iteration `i` resumes with `--zones N --iteration-start i`, alone: the option applies to every zone of the call. Once a zone has run its final relocation that last set is deleted too (up to ~74 GB, read by nothing downstream) unless `--keep-grid` is given; a partial campaign keeps it as the resume input. `loc_ssst_corr<i>/` (per-iteration locations, read by `ssst_evolution.py`, `plot_pdf_cloud.py`, `ssst_corrections.py`) are kept.
- **NLLoc's RAM scales with an event's arrival count**: for 2-D grids it holds one full grid per arrival while locating an event. The SSST grids are therefore re-gridded at **0.1 km** (`GenSSSTRunParams.timeGridSpacing`, same 450 × 40 km extent) against the NLL stage's 0.05: ~29 → ~7.4 MB per arrival. At 0.05 the 2017 Maupasacq events (up to 726 picks, 205 events > 200) needed ~21 GB each, and round-robin chunks hit them together since they cluster in time — this is what exhausted 48 GB. Measured at 0.1: 5.4 GB / 89 s for the 726-arrival event, and a 101-arrival event moves 6/18/40 m (x/y/z), 6 ms. `build_grids()` rebuilds grids whose header does not match the control file's `VGGRID`, so grids left at another spacing are never silently reused.
- **`NLL_run/pdf_metrics.py`** — last step of `run_SSST.py` (after the merge and the rematch): reads the per-event `.scat` clouds of each zone's final SSST iteration and rewrites `RESULT/SSST_result.csv` in place with the location-PDF quality columns, then saves the diagnostic figures below. Non-fatal there (the results are already written) and idempotent, so it can be rerun standalone on any campaign; ~95 s for ~47 k events.
  ```bash
  python NLL_run/pdf_metrics.py --run-name ssst_run2
  python NLL_run/pdf_metrics.py --run-name ssst_run2 --figures false   # metrics only
  ```
  Uses its own `.scat` reader — **not** `obspy.io.nlloc.util.read_nlloc_scatter`, which does `np.fromfile(...)[4:]` and silently drops the first 3 samples of every file (4 records dropped where the header is 1).

  Figures land in `complem_figures/pdf_metrics/` (plotting is wrapped: a failure there never touches the already-written CSV):
  - `<run>_metrics_vs_quality.pdf` — Ψ / η against depth, RMS, Nphs, Gap, Dist (hexbin density + median/IQR over equal-count bins; Ψ row: ±2 null band and −2 flag; η row: per-bin rate of η ≥ 0.10 on a right axis)
  - `<run>_error_vs_quality.pdf` — the inverse view: the reported error `true_erh` / `true_erz` (log axis) against RMS, Gap, Nphs, nearest-station distance, Ψ, η, and a box split kept / flagged (Ψ < −2 or η ≥ 0.10). Each panel reports Spearman ρ **and** ρ given Nphs, because the phase count masks part of the link between RMS and ERH — RMS rises with it and ERH falls: the marginal ρ is +0.22, the Nphs-controlled one +0.66 (15 Oct 2026 run: +0.37 and +0.72)
  - `<run>_gridmap.pdf` — median Ψ, Ψ flag rate and η flag rate as lon/lat windowed maps, on the shaded relief of `complem_figures/basemap_lines.draw_relief` (as is `_gridmap_depth`; `--no-dem` off, missing cache → no relief)
  - `<run>_gridmap_depth.pdf` — those maps split into depth quartiles, colour scale shared per row
  - `<run>_voxels_<metric>.html` — interactive 3-D lat/lon/depth cells (Plotly)

  Ψ is null-normalized per event (its own `C68_sigma_n`), so nothing breaks when `n_scat` is not near-constant as it happens to be in `ssst_run1`. η reproduces exactly the values of the report (checked on 900 events of the 15 Oct run, |Δ| ≤ 1e-16).

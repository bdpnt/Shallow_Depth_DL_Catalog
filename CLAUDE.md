# CLAUDE.md — Shallow_Depth_DL_Catalog

## Project Overview

Shallow_Depth_DL_Catalog is an earthquake catalog processing and relocation pipeline focused on the **Pyrenees region**, covering seismicity from **1978 to 2025**.

The goal is to produce a unified, publication-quality earthquake catalog with harmonized magnitudes and improved hypocenter locations, by integrating data from 5 independent seismic networks.

**Area of interest** — three different extents are in play, and they are not the same:
- the RESIF FDSN query box, lat **41–44** / lon −3 to 4 (`lat_min` … `lon_max` in `fetch_all_bulletins.py`) — the only coordinate filter applied at fetch time, and only to RESIF (ICGC's list is limited to its own "locals" area);
- the AOI filter proper (`global_obs/filter_events_by_aoi.py`), which is **not a rectangle**: two oblique half-planes applied to every source — south of (44.00 N, −0.25 E)→(43.25 N, 3.50 E) and north of (42.50 N, −2.25 E)→(42.00 N, 0.25 E) — plus a per-source line that keeps **RESIF only north** of (43.00 N, −2.25 E)→(42.00 N, 2.25 E) and **IGN/ICGC only south** of (43.75 N, −2.25 E)→(42.00 N, 6.25 E). LDG and OMP get no per-source line;
- the 6 NLL zone boxes (`_ZONES` in `run_NLL.py`), whose union is what actually gets relocated.

`obs/GLOBAL.obs` spans lat 41.30–44.16, lon −2.99 to 4.06.

---

## Pipeline Summary

Seven stages, each with an orchestrator script. Per-stage detail (parameters, measured counts, rationale) lives in path-scoped rules under `.claude/rules/`, loaded automatically when a matching file is read or edited — **read the relevant rules file before answering a question about a stage without opening its code**.

| # | Stage | Script | Output | Rules file |
|---|---|---|---|---|
| 1 | Station inventory fusion | `build_global_inventory.py` (`fetch_inventory/`) | `stations/GLOBAL_inventory.xml`, `GLOBAL_code_map.txt` | `inventory.md` |
| 2 | Catalog fetching & conversion | `fetch_all_bulletins.py` (`fetch_obs/`) | six `obs/*.obs` (75 925 events, counted after stage 3 has filtered them in place) | `fetch_harmonize.md` |
| 3 | Catalog harmonization | `build_global_bulletin.py` (`global_obs/`) | `obs/GLOBAL.obs` (57 849 events) | `fetch_harmonize.md` |
| 4–5 | NLL relocation (6 zones) + rematch | `run_NLL.py` (`NLL_run/`) | `RESULT/NLL_result.csv`, `obs/NLL_result.obs` (51 692) | `nll.md`, `results_format.md` |
| 5b | External pick ingestion (**required**) | `add_temp_picks.py` (`temp_picks/`) | `obs/NLL_result_augmented.obs` | `temp_picks.md` |
| 6 | SSST relocation + PDF metrics | `run_SSST.py` | `RESULT/SSST_result.csv`, `obs/SSST_result.obs` (47 126) | `ssst.md`, `results_format.md` |
| 7 | QuakeML export | `final_steps.py` | `RESULT/FINAL*.xml` | `export.md` |

**Counts** (table above, README, rules files) are those of the final run (`ssst_run2`, 28–30 December 2026) unless a date or another run is given: 79 411 events out of stage 2, 75 925 after stage 3's area filter and de-duplication, 57 849 events / 1 339 727 picks in `GLOBAL.obs` before the 80 km cut (542 971 picks removed by it), 51 692 events after NLL, 47 126 after SSST. Values that were not measured again keep their date.

Figures and diagnostics: `complem_figures/` → `complem_figures.md` (and `ssst_corrections.md`).

### Cross-cutting conventions
- Python coding conventions (module layout, logging, public API + CLI, return dicts): `.claude/rules/python_patterns.md`, loaded when any `.py` file is touched.
- `PUBLIC_ID PYRENEES_%06d`, assigned in stage 3 in chronological order, is the join key of every later stage.
- **Published hypocentres are the location-PDF expectation, not the maximum-likelihood point** (`LOCHYPOUT ... SAVE_NLLOC_EXPECTATION`): `latitude`/`longitude`/`depth` in `RESULT/*.csv` equal `expect_*`, and RMS/Gap/Dist/origin time are re-evaluated there. The ML point is kept as `maxlike_*`. The `complem_figures` maps and sections default to the expectation; `--solution maxlike` switches, in `event_maps`, `depth_histogram`, `cross_section_panels`, `pick_cross_section`, `profile_location_map` and `seismicity_3d` only.
- **Whole-km spikes in the ML depths are a grid artefact, much weaker since `ssst_run2`** (share of `maxlike_depth` within 25 m of a whole km, 5 % by chance: 25.1 % in the October 2026 run, 11.4 % now; `expect_z` stays at ~5 % in both). Two parts:
  - *Removed*: the last SSST step, smoothing length L = 1 km (not the grid spacing, still 1 km). It took the October run from 11.7 % (L = 5 km) to 24.5 % (all zone solutions); `ssst_run2` stops at L = 5 km and gives 11.3 %. The other changes between the two runs (picks, bulletins, elevations, NonLinLoc patches, 5000 scatter points) account for only ~0.4 point. Likely mechanism, not proven: with L equal to the node spacing, corrections differ sharply between neighbouring nodes, and interpolation puts kinks in the likelihood.
  - *Remaining (~11 %, of which 5 % is chance)*: tied to the 1 km `LSGRID`/`LSOUTGRID` nodes. It appears from the first corrected grids (L = 9999 km, nearly uniform corrections) and follows the nodes when the grid is shifted (zone 6 test); a 0.5 km vertical grid weakens it without removing it. Probably the interpolation of travel times stored at 1 km (inferred).
  - Not SSST effects: the edge at 4 km (velocity interface, present before SSST) and the pile-up at −3 km (top of the search grid, poorly constrained events; 1 289 → 1 823 events, as the L = 1 km step used to reduce it).
  - Do not put L = 1 km back, and do not use ML depths as independent depth estimates or training labels. Sources: `~/Desktop/Claude_Tasks/ML_depth_spikes/report/` (10 Dec 2026) and `LSGRID_depth_report_files/` (30 Sept 2026); the `ssst_run2` values were measured on 30 Dec 2026.
- Pick uncertainty is assigned, not measured: **0.05 s P / 0.15 s S** everywhere (fetch, added picks), written on each pick line, which is what NLLoc reads (`LOCQUAL2ERR` does not set it), except OMP, whose quality digits set it per phase (P 0.05/0.10 s, S 0.15/0.30 s, digit 4 dropped; `fetch_obs/OMP.py`), and the added `TEMP_OTH` and `TEMP_SIS` picks, on the same principle (`temp_picks/convert_picks.py`).
- `pyr:usable` = `Ψ ≥ −2` **and** `η < 0.10` **and** `RMS ≤ 1 s` **and** metrics present — Ψ = `(C68 − 0.6827)/C68_sigma_n` (standardized coverage deviation), η = secondary-peak ratio (D4.2 v3 Sect. 3.2); thresholds in `NLL_run/quality_flags.py`, the single definition for `pdf_metrics.py`, `export_quakeml.py` and the figures.
- `station_priority()` (stage 1) is the rule for picking a co-located group's representative (merge, GTSRCE files, QuakeML export); the 80 km filter and `match_picks.py` simply take the first station listed.
- The 1-D velocity model `Pyrenees_1D` exists twice (NLL control file and `temp_picks/models/*.nd`). The 0–11 km nodes must match, and nothing checks it; the `.nd` files differ on purpose otherwise (linear gradients, no 34 km layer: `temp_picks.md`).
- **NonLinLoc is a locally patched build**, called by absolute path (`_NLL_BIN` in `NLL_run/run_zone.py` and `run_ssst.py` → `../NonLinLoc_fixed/src/bin`). Some patches change the locations (`*` picks, station-density weights, per-event random seed from `PUBLIC_ID`): the official build does not reproduce the catalog. See its `README_TEMPORARY.md` and `README_PATCHES.md`.

### ⚠ Hazards — read before running anything
- ⚠ Stage 1 — **This stage is interactive and cannot run unattended.** `merge_station_inventories.check_inventory()` prompts at the terminal for every station code appearing in more than one network, and the operator's answers are only written to the log (`fetch_inventory/console_output/`), never read back — `GLOBAL_inventory.xml` is not reproducible from code + inputs alone
- ⚠ Stage 3 — **Step 5 is interactive** — `find_and_merge_doubles` prompts per group, once per source catalog (6 times). Auto-merge only for pairs within 0.15 s / 10 km. These choices are logged (kept/dropped `BulletinID`s, which are line numbers in the bulletin at that moment)
- ⚠ **`build_global_bulletin.py` must not be re-run on already-processed bulletins.** `remap_picks_to_unified_codes` rewrites `obs/*.obs` **in place** and is not idempotent: on a second run it parses the already-substituted code (`FR.0041` → station name `0041`), finds no match, and **deletes the pick**. Remap and fusion take the six source bulletins as an explicit list (`_source_catalogs` in `build_global_bulletin.py`, whose order is the fusion order), so later-stage outputs left in `obs/` are never touched — but the six themselves must come fresh from stage 2
- ⚠ Stage 3 — **run `build_global_bulletin.py` from the project folder, in the user's own terminal.** From another folder the magnitude models (relative paths) are not found and the magnitudes stay unconverted, with only a warning. From Claude's shell its `conda run` calls get the wrong Python (see Environments) and it stops at step 4, after the bulletins have been rewritten
- `add_temp_picks.py` **can** be re-run: it starts from `obs/NLL_result.obs`, never modified, and overwrites `obs/NLL_result_augmented.obs`; after an interruption, re-run it (the file left behind lacks the later sources). It needs `temp_picks/pick_files/Pamplona_PN_picks.txt` from `../PhaseNet_Pamplona` first.
- ⚠ Two stages reach the network: stage 2 (RESIF and ICGC downloads) and stage 1's EU-DEM elevation check (under a minute, queried before the prompts); `--no-dem` on `merge_station_inventories.py` skips it. Underground stations must be in `DEM_BLACKLIST`.

> ⚠️ `python run_NLL.py` starts the full pipeline immediately: it rewrites `obs/GLOBAL.obs` in place, regenerates the zone `.obs`/`.in` files, and begins building travel-time grids. Its only option is `--decaff`. `--help` is safe on every entry point and starts nothing; without it, all of them start immediately. `run_gamma_detection.py` and the `zone_Arette/` scripts have no `--help` and start whatever the arguments.

**Sleep.** `fetch_all_bulletins.py`, `run_NLL.py` and `run_SSST.py` keep the Mac awake by default (`NLL_run/keep_awake.py`: `caffeinate -i -w <pid>`, released by itself when the process ends, crash or kill included); `--decaff` turns it off. `-i` blocks idle sleep only — closing the lid still sleeps a laptop. This only freezes `run_NLL.py` and `run_SSST.py` (no timeouts, so they resume on wake), but can stop `fetch_all_bulletins.py`, whose network requests time out: a new run then requests only the missing ICGC bulletins, and keeps `org_catalogs/RESIF_20-25.xml` if it exists.

> **Environments**: `seisbench_env` is the project default — the whole pipeline (`build_global_inventory.py` → `final_steps.py`) runs in it unprefixed. `pygmt_env` is the only exception, for the modules importing PyGMT or `xarray`.
> - `seisbench_env` → `generate_complem_figures.py` (depth histograms, Gutenberg-Richter, depth maps, error maps)
> - `pygmt_env`     → `generate_complem_maps.py` (event maps for each zone and the merged NLL catalog), `cross_section.py`, `cross_section_panels.py`, `profile_location_map.py`, `aoi_map.py`, `source_depth_maps.py`, `ign_ldg_full_comparison.py`, `station_map.py`, `zone_map.py`, `event_maps.py`, `basemap_lines.py --dump`, `zone_Arette/plot_cross_section.py`, `zone_Arette/plot_arette_nll_map.py`, and the two `build_global_bulletin.py` steps it launches itself via `conda run` (`filter_events_by_aoi.py`, `plot_global_catalog_map.py`)
>
> ⚠ **In Claude's shell, `conda run -n pygmt_env python` resolves to `seisbench_env`'s Python** (`which python` → `/opt/miniconda3/envs/seisbench_env/bin/python`) and fails with `No module named 'pygmt'`. Call the interpreter by path instead: `/opt/miniconda3/envs/pygmt_env/bin/python <script>`. The `conda run` calls inside `build_global_bulletin.py` fail the same way from Claude's shell; the October 2026 run got past them. Check in the user's terminal: `conda run -n pygmt_env python -c "import pygmt"`.

---

## Key Data Formats

### `.obs` (custom seismic bulletin)
- One block per event, separated by blank lines
- Event line starts with `# `: origin time, location, magnitude, phase count, quality parameters (horizontal/vertical uncertainty, azimuth gap, RMS); from stage 3 on, a `PUBLIC_ID PYRENEES_%06d` line follows
- Following lines: one pick per station and phase (station code, phase P/S, arrival time, uncertainty)

Result CSV columns: see `.claude/rules/results_format.md`.

---

## Git Workflow

- All AI-generated commits go to the **`claude` branch**, never to `main`
- Commit messages must be clean and descriptive so changes are understandable without reading the diff
- Use the format `type: description` — e.g. `fix: ...`, `feat: ...`, `docs: ...`. Never use scoped form `fix(module): ...`
- **Never push automatically to main** — commit and push to the **`claude` branch** without asking, but notice the user
- The user reviews changes locally and decides when to merge or push to `main`

### Pull Request Format
- PR body: **Summary section only** (bullet points of what changed and why). No "Test plan" section.

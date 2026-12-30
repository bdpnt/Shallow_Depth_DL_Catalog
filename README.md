# Shallow_Depth_DL_Catalog

A pipeline for building a unified, publication-quality earthquake catalog for the **Pyrenees region**, integrating data from five independent seismic networks over the period **1978–2025**. The merged catalog spans lat 41.30–44.16, lon −2.99 to 4.06; the area of interest is an oblique polygon rather than a box, and differs by source — see [Area of interest](#area-of-interest).

The workflow covers catalog fetching, station inventory fusion, magnitude harmonization, event merging, two-stage probabilistic earthquake relocation with NonLinLoc (per-station delay corrections, then iterative SSST), and result visualization.

---

## Table of Contents

- [Overview](#overview)
  - [Area of interest](#area-of-interest)
- [Project Structure](#project-structure)
- [Conventions](#conventions)
- [Pipeline](#pipeline)
  - [1. Station Inventory Fusion](#1-station-inventory-fusion)
  - [2. Catalog Fetching & Conversion](#2-catalog-fetching--conversion)
  - [3. Catalog Harmonization](#3-catalog-harmonization)
  - [4. Earthquake Relocation (NonLinLoc)](#4-earthquake-relocation-nonlinloc)
  - [5. Post-relocation Processing](#5-post-relocation-processing)
  - [6. External Pick Ingestion (temp_picks)](#6-external-pick-ingestion-temp_picks)
  - [7. SSST Relocation](#7-ssst-relocation)
  - [8. Final Bulletin Export](#8-final-bulletin-export)
- [Complementary Analysis](#complementary-analysis)
- [Dependencies](#dependencies)
- [A note on AI assistance](#a-note-on-ai-assistance)

---

## Overview

Five seismic catalogs are integrated:

| Source | Network | Format | Period |
|--------|---------|--------|--------|
| RESIF | French national network | FDSN / QuakeML | 2020–2025 |
| ICGC | Catalan network | Web / text | 2020–2025 |
| IGN | Spanish national network | Text | 2020–2025 |
| LDG | French seismological bulletin | Text | 2020–2025 |
| OMP | Pyrenean Observatory | Text / .mag | 1978–2019 |

All catalogs are converted to a common `.obs` format, magnitudes are harmonized towards a common **ML (LDG)** scale, and events are merged into a single `GLOBAL.obs` bulletin.

> **Only three of the five sources need a conversion model.** `MLv` (RESIF), `mb_Lg` (IGN) and ICGC's `ML` are regressed onto ML LDG; **the OMP ML is already equivalent to the LDG ML** for the pre-2020 events it covers, so no model is applied to it and none is needed. In `GLOBAL.obs`: 38 513 events `ML OMP`, 18 376 `ML LDG`, and 960 `MD LDG` — the last being LDG's own duration magnitude, kept as `MD` and identifiable by its `MagType`. Note that no OMP→LDG regression could have been fitted in any case, since OMP ends in 2019 and LDG is fetched only from 2020, leaving no overlapping event pair.

### Area of interest

Three different extents are in play:

- **The fetch box**, lat 41–44 / lon −3 to 4, applied as an FDSN query parameter to **RESIF only** (`lat_min` … `lon_max` in `fetch_all_bulletins.py`). ICGC's event list is limited to its own "locals" area; IGN, LDG and OMP are regional files.
- **The AOI filter** (`global_obs/filter_events_by_aoi.py`), which is **not a rectangle**. Two oblique half-planes apply to every source — events must lie south of the line (44.00 N, −0.25 E) → (43.25 N, 3.50 E) and north of (42.50 N, −2.25 E) → (42.00 N, 0.25 E), so the bounds follow the trend of the range rather than parallels. A third, **per-source** line implements a division of labour: **RESIF is kept only north** of (43.00 N, −2.25 E) → (42.00 N, 2.25 E), **IGN and ICGC only south** of (43.75 N, −2.25 E) → (42.00 N, 6.25 E), with a deliberate overlap band where all three contribute and the fusion arbitrates. LDG and OMP get no per-source line.
- **The 6 NLL zone boxes**, whose union is what actually gets relocated — and which do not cover the whole AOI (see [§4](#4-earthquake-relocation-nonlinloc)). Earthquakes are then relocated using **NonLinLoc** across 6 geographic sub-zones, and final results are compiled into `RESULT/NLL_result.csv` and `obs/NLL_result.obs`. After external picks are ingested (`obs/NLL_result_augmented.obs`), a final **SSST** relocation stage (`run_SSST.py`, iterative NLLoc + Loc2ssst) produces `RESULT/SSST_result.csv` and `obs/SSST_result.obs`.

---

## Project Structure

```
Shallow_Depth_DL_Catalog/
│
├── fetch_all_bulletins.py        # Entry point: fetch & convert all catalogs
├── build_global_inventory.py     # Entry point: fuse all station inventories
├── build_global_bulletin.py      # Entry point: harmonize & merge catalogs
├── run_NLL.py                # Entry point: run NLL relocation (6 zones) and finalize the catalog
├── add_temp_picks.py             # Entry point: augment NLL_result.obs with external picks
├── run_SSST.py               # Entry point: SSST relocation of the augmented catalog
├── final_steps.py                # Entry point: export the final QuakeML bulletin
├── generate_complem_figures.py   # Entry point: matplotlib figures
├── generate_complem_maps.py      # Entry point: PyGMT event maps
├── run_gamma_detection.py        # Standalone: PhaseNet + GaMMA detection (not in the pipeline)
│
├── fetch_obs/                # Catalog fetching & .obs conversion modules
│   ├── RESIF.py
│   ├── ICGC.py
│   ├── IGN.py
│   ├── LDG.py
│   └── OMP.py
│
├── fetch_inventory/          # Station inventory fusion modules
│   ├── merge_station_inventories.py
│   ├── _remove_fdsn_duplicates.py
│   ├── _fill_missing_elevations.py
│   └── _convert_csv_to_stationxml.py
│
├── global_obs/               # Catalog harmonization modules
│   ├── remap_picks_to_unified_codes.py
│   ├── list_magnitude_types.py       (standalone; not in the pipeline)
│   ├── generate_magnitude_models.py
│   ├── apply_magnitude_models.py
│   ├── add_temporary_picks.py        (superseded by temp_picks/; not in the pipeline)
│   ├── filter_events_by_aoi.py
│   ├── fuse_bulletins.py
│   └── plot_global_catalog_map.py
│
├── NLL_run/                  # NonLinLoc workflow modules
│   ├── run_zone.py                  # Run Vel2Grid → Grid2Time → NLLoc for one zone
│   ├── generate_regional_runfiles.py
│   ├── append_station_delays.py
│   ├── export_locdelay_info.py
│   ├── parse_nll_output.py          (deprecated)
│   ├── filter_distant_picks.py
│   ├── match_pre_post_relocation.py
│   ├── merge_regional_results.py
│   ├── generate_ssst_runfiles.py    # SSST: derive control files from the NLL run files
│   ├── reformate_obs.py             # SSST: split a bulletin into per-event .nlloc_obs
│   ├── run_ssst.py                  # SSST: iterative NLLoc + Loc2ssst workflow (one zone)
│   ├── pdf_metrics.py               # SSST: location-PDF quality metrics from .scat clouds + their figures
│   ├── quality_flags.py             # Ψ / η / RMS thresholds behind pyr:usable (single definition)
│   ├── keep_awake.py                # Keep the Mac awake during fetch_all_bulletins.py / run_NLL.py / run_SSST.py
│   ├── export_quakeml.py            # Final: merge .obs + result CSV into a QuakeML bulletin
│   └── crop_quakeml.py              # Standalone: crop the exported QuakeML to a lat/lon box
│
├── complem_figures/          # Visualization & statistical analysis
│   ├── event_maps.py
│   ├── profile_location_map.py
│   ├── aoi_map.py
│   ├── source_depth_maps.py
│   ├── ign_ldg_full_comparison.py
│   ├── depth_maps.py
│   ├── d90_maps.py
│   ├── displacement_map.py
│   ├── error_maps.py
│   ├── error_vs_quality.py
│   ├── depth_histogram.py
│   ├── depth_histogram_compare.py
│   ├── gutenberg_richter.py
│   ├── magnitude_regression.py
│   ├── cross_section.py
│   ├── cross_section_panels.py
│   ├── pick_cross_section.py
│   ├── station_map.py
│   ├── zone_map.py
│   ├── network_history.py
│   ├── event_ranking.py
│   ├── plot_pdf_cloud.py
│   ├── plot_pdf_cloud_2d.py
│   ├── ssst_evolution.py
│   ├── seismicity_3d.py
│   ├── ssst_corrections.py
│   ├── temporary_network_impact.py
│   ├── station_colocation.py
│   ├── workflow_diagram.py
│   └── basemap_lines.py      # GMT borders/shorelines cached for the matplotlib maps
│
├── zone_Arette/              # Focused analysis of the Arette seismic zone
│
├── temp_picks/               # External pick ingestion & QC sub-pipeline
│   ├── build_theoretical_tables.py  # Compute P/S travel-time bands (Pyrocko/cake)
│   ├── merge_omp_picks.py           # Merge yearly OMP/PhaseNet CSV files
│   ├── merge_pyrenees_picks.py      # Merge RaspberryShake/PhaseNet text files
│   ├── convert_picks.py             # Convert external pick files to .obs format
│   ├── match_picks.py               # Match converted picks to bulletin events
│   ├── sort_picks.py                # Sort picks by arrival time within each event
│   ├── plot_travel_times.py         # Plot theoretical bands vs observed picks
│   ├── models/                      # Velocity model files (.nd)
│   ├── all_picks/                   # Raw external datasets (gitignored, required)
│   ├── pick_files/                  # Merged and converted pick files, plus three hand-placed inputs
│   ├── tables_Pyr.csv               # Computed travel-time table
│   ├── figures/                     # Output figures
│   └── console_output/              # Log files
│
├── org_catalogs/              # Raw catalogs: IGN, LDG, OMP placed by hand; RESIF, ICGC downloaded here by stage 2
├── faults/                   # Fault traces for the maps (gitignored)
├── obs/                      # .obs bulletin files (source + merged)
├── stations/                 # Station inventories (XML + unified)
├── run/                      # NLL working directory
│   ├── nll/                  # NLL run configuration files (.in) + locdelays/
│   ├── nll_model/            # Velocity model grids (NLL)
│   ├── nll_time/             # Travel time grids (NLL)
│   ├── nll_loc/              # NLL output files per zone
│   ├── ssst/                 # SSST control files (.in), per-zone tmp/, log/ (run journals)
│   ├── ssst_model/           # Velocity model grids (SSST, P+S)
│   ├── ssst_time/            # Travel time grids (SSST, P+S)
│   ├── ssst_loc/             # SSST output per campaign (iterations + final locations)
│   └── ssst_corrections_cache/ # Parse cache of complem_figures/ssst_corrections.py
├── RESULT/                   # Merged relocation results (.csv)
└── mag_model/                # Saved magnitude conversion models
```
(`obs/nlloc_obs/GLOBAL_<N>/` holds the per-event `.nlloc_obs` files of the SSST stage.)

---

## Conventions

All Python scripts in this project share the same interface contract:
- **CLI**: every entry point listed above and every pipeline or figure module with a command line accepts `--help`. Exceptions: `run_gamma_detection.py` and the `zone_Arette/` scripts start immediately, `--help` or not; `NLL_run/keep_awake.py`, `NLL_run/quality_flags.py` have no command line
- **Public API**: every pipeline and figure module is importable as a Python package (e.g. `from temp_picks.match_picks import match_picks`); the `zone_Arette/` scripts are not, most of them run on import
- **Logging**: timestamped log files are written to a `console_output/` directory local to each sub-pipeline (SSST run journals go to `run/ssst/log/`; `complem_figures/` writes no log)
- **Environments**: everything runs in `seisbench_env`, except the modules that draw with PyGMT, which need `pygmt_env`: `generate_complem_maps.py`, `event_maps.py`, `profile_location_map.py`, `aoi_map.py`, `source_depth_maps.py`, `ign_ldg_full_comparison.py`, `cross_section.py`, `cross_section_panels.py`, `station_map.py`, `zone_map.py`, `basemap_lines.py --dump`, and steps 4 and 7 of `build_global_bulletin.py`, which it launches itself

> **The counts in this document** are those of the final run (`ssst_run2`, 28–30 December 2026) unless a date or another run is given; values that were not measured again keep their date. In short: 79 411 events out of stage 2, 75 925 after stage 3's area filter and de-duplication, 57 849 events and 1 339 727 picks in `GLOBAL.obs` before the 80 km cut (542 971 picks removed by it), 51 692 events in `NLL_result.csv` and 47 126 in `SSST_result.csv`.

---

## Pipeline

Entry points, in execution order:

```
build_global_inventory.py → fetch_all_bulletins.py → build_global_bulletin.py
→ run_NLL.py → add_temp_picks.py → run_SSST.py → final_steps.py
```

### 1. Station Inventory Fusion

**Script:** `build_global_inventory.py`  
**Module:** `fetch_inventory/merge_station_inventories.py` → `merge_inventory()`

Merges all station XML inventories into a single unified inventory: 4 FDSN sources (RESIF 346 stations, ICGC 262, ORFEUS 103, GFZ 12), 12 OMP/temporary deployments (1 691 stations), and the SISCAN/MISTERIOS stations absent from the others (33, added 2026-12-27). Each station receives a unique code of the form `NET.NNNN`; stations within 20 m of each other share a code, inheriting that of the group's **best-ranked** member. 2 447 stations in → 2 184 retained across 46 networks, grouped into 2 026 unique codes.

The ranking is `station_priority()` in `merge_station_inventories.py`, and it is the **single rule** used everywhere a group of co-located stations has to yield one representative — the code it lends the group, the coordinates and elevation written into the NonLinLoc `GTSRCE` lines ([§4](#4-earthquake-relocation-nonlinloc)), and the station name resolved in the QuakeML export ([§8](#8-final-bulletin-export)). Lowest wins: **permanent network** (`FR RA RD ES CA LC AM`, the `perm` rows of `stations/all_networks.xlsx`) before temporary; **RESIF/RENASS** (`FR RA RD`) among the permanent ones; a station carrying a **real elevation** before one left at 0; the `XX` placeholder last; oldest `start_date` breaking ties. Before this rule the three stages each picked a different member of the same group.

One wrinkle the rule has to survive: the in-group elevation fill (a member without an elevation inherits the representative's) **erases its own third criterion**. Once a member has inherited the winner's elevation, that term goes neutral, and a later reader re-deriving the ranking could hand the group to a different station than the merge did. The record of who won is not lost, though — it is the code's own prefix, `AM.0043` being an `AM` code because an `AM` station won it. So every consumer that re-derives the representative *after* the merge passes the code to `station_priority()`, which adds a last term preferring the member whose network matches that prefix. The merge itself must not pass it: it is what assigns the codes, so the term would be circular there. Without it exactly one group of 80 ends up labelled after one station and described by another.

Station elevations are checked against the EU-DEM 25 m model (OpenTopoData API): a missing value, or a declared one more than 10 m away, is replaced by the DEM value. Stations in `DEM_BLACKLIST` (`merge_station_inventories.py`) keep their declared elevation; it holds the Canfranc tunnel site (`LC.CANF` / `IB.E149`). A station's elevation enters the travel-time computation directly. This is the **only step of stage 1 that reaches the network** (stage 2 also does, to download RESIF and ICGC); the API is queried before the interactive prompts, and `--no-dem` on `merge_station_inventories.py` skips it.

OMP CSV data is pre-processed with `_remove_fdsn_duplicates.py` and `_convert_csv_to_stationxml.py`. These two are **standalone tools run by hand** per deployment — `build_global_inventory.py` imports neither. `_remove_fdsn_duplicates.py` assigns the placeholder network code `XX` to OMP stations, which is what the `XX`-last term of the ranking resolves. The third, `_fill_missing_elevations.py`, is also run by hand on the CSVs (through its `_get_elevation()`); `merge_station_inventories` imports only its `get_elevations()`, for the DEM check above.

> ⚠️ **This stage is interactive and cannot run unattended.** `merge_inventory` calls `check_inventory()` unconditionally, which prompts at the terminal for every station code appearing in more than one network and asks which network(s) to remove. There is no flag and no non-interactive path. The operator's answers are written to the log in `fetch_inventory/console_output/` but never read back, so `stations/GLOBAL_inventory.xml` is not reproducible from the code and the inputs alone — re-running the stage means re-making every one of those judgements. Step 5 of [stage 3](#3-catalog-harmonization) has the same limitation. An answer is one or more network codes separated by commas; an empty one removes nothing. A mistyped code removes nothing either, but is logged as typed. At the prompts for `SC01`–`SC15` (networks `24` and `SC`), remove nothing: these are different stations.

**Outputs:**
- `stations/GLOBAL_inventory.xml` — unified StationXML inventory
- `stations/GLOBAL_code_map.txt` — mapping between original and unified station codes

---

### 2. Catalog Fetching & Conversion

**Script:** `fetch_all_bulletins.py`  
**Modules:** `fetch_obs/` (one module per source)

Downloads or reads each catalog and converts it to the `.obs` format. RESIF and ICGC are fetched dynamically (RESIF only if `org_catalogs/RESIF_20-25.xml` does not exist: delete it to refresh); IGN, LDG, and OMP are read from local files in `org_catalogs/`. The run keeps the Mac awake (`caffeinate -i`); pass `--decaff` to let it idle-sleep.

The ICGC download takes 3 to 4 hours: its server needs about 1.6 s per bulletin and serves about one per second in total, so `fetch_obs/ICGC.py` sends 3 requests at once and no more. It can be interrupted: each bulletin is saved in `org_catalogs/ICGC_20-25.txt.part` as it arrives, a new run requests only the missing ones, and `ICGC_20-25.txt` is written once complete. Bulletins already in `ICGC_20-25.txt` are **not** downloaded again; delete the file to refresh them. An incomplete download stops the pipeline instead of being converted. ICGC lists 16 events for which it only returns an error page; they are named in `ERR_ICGC_20-25.txt`.

**Outputs:** **six** `.obs` files in `obs/` — five sources, but OMP contributes two. The table gives them as stage 3 leaves them, after it has rewritten them in place (area filter, de-duplication); straight out of stage 2 they hold about 3 500 more events:

| Source | File | Events | Picks |
|---|---|---|---|
| OMP | `OMP_78-19.obs` | 37 859 | 735 139 |
| RESIF | `RESIF_20-25.obs` | 11 405 | 207 727 |
| ICGC | `ICGC_20-25.obs` | 9 510 | 295 415 |
| LDG | `LDG_20-25.obs` | 7 969 | 280 647 |
| IGN | `IGN_20-25.obs` | 7 004 | 158 548 |
| OMP | `OMP_2016.obs` | 2 178 | 52 092 |
| | **Total** | **75 925** | **1 729 568** |

`OMP_2016.obs` is a **re-picked version of 2016** — 2 178 events against 1 568 for the same year inside `OMP_78-19.obs`. Both files are fused; the fusion resolves 1 524 of the overlapping pairs by loose matching confirmed on shared P picks.

Three selection decisions are made here and are not revisited later:

- **Only manual P/S picks are kept** — by `evaluation_mode` for RESIF, by a GSE2 `Qual` flag starting with `m` for IGN and ICGC. LDG and OMP are manual by construction. RESIF picks with a time weight of 0 — attached to the event but not used by RESIF to locate it — are dropped (since 2026-12-28; 21 824 of 241 218, median residual 1.0 s within 80 km against 0.14 s for the others). In `ssst_run1` they were ordinary picks, 7 846 of them in the final catalog. IGN picks not used in IGN's location (no `T` in the `Def` column) are dropped too (2 449 of 181 431, 74 of them in the `ssst_run1` catalog); `ICGC.py` drops a pick only when that column is explicitly empty (`___`; any other unexpected value is kept and logged), and no unused manual pick was found in the 294 events checked. In IGN and ICGC bulletins a manual pick is any `Qual` starting with `m`: until 2026-12-28 only `m__` was kept, which lost the picks with a polarity (`mc_`, `md_`; 1 200 used IGN picks, about 1–2 % of ICGC's).
- **An event with no usable magnitude is dropped entirely**, picks included: RESIF needs a non-automatic `MLv`, LDG an ML or else an MD, IGN and ICGC take their first magnitude whatever its type, OMP anything but its −9.9 "no magnitude" code.
- **RESIF, ICGC, IGN and LDG cover 2020–2025 only**; the entire 1978–2019 record comes from OMP. The catalog is therefore not homogeneous in source composition across time, which any completeness or rate analysis has to account for.

**Negative magnitudes.** Every source is read with a minimum magnitude of −5, i.e. all events with a magnitude are kept: `mag_min` in `fetch_all_bulletins.py` for RESIF and ICGC, a fixed test in `IGN.py`, `LDG.py` and `OMP.py`. ICGC magnitudes are often negative (about 30 % of its events). Until 2026-12-28 the minus sign was lost: an ML −1.0 event was read as 1.0 and entered `GLOBAL.obs` as ML LDG 1.91. **The `ssst_run1` catalog, and the ML ICGC → ML LDG model fitted for it, carry this error.** `fetch_obs/OMP.py` had the same error until 2026-12-28 (98 events, 72 in `OMP_78-19` and 26 in `OMP_2016`, down to ML −1.0); its small negative values written without a leading zero (`-.5`) were read correctly.

**LDG dates 93 picks one day late.** In LDG's arrivals export, 93 picks (77 events) carry the date of the day after their event while hour, minute and second are right — LDG's own residual on them stays small (e.g. `ATE Sg 11/02/2021 22:51:38.40` for an event at 10/02/2021 22:51:16, residual 0.32 s). `fetch_obs/LDG.py` moves any pick lying 1 day ± 300 s after its origin back one day and logs the count; no other LDG pick lies more than 300 s from its origin.

**OMP prints the wrong hour on 103 lines.** On these lines of `OMP_78-19.mag`, S readings just after the hour (only two also have a P), the hour is still the previous one (`19 0` for 20:00). `fetch_obs/OMP.py` adds one hour to a line only when OMP's own travel time (TPOBS) shows that exactly one is missing, within 0.5 s, and logs the count. Until 2026-12-28 these picks were written one hour early. Other implausible times are deliberately left alone: no rule separates them safely from good picks, and EDT tolerates a few outliers.

**Pick uncertainty is assigned, not measured.** No source bulletin publishes a per-pick timing error, so one is supplied: **0.05 s for P, 0.15 s for S**. The value is written on each pick line, which is where NonLinLoc reads it, and the same two are reused for externally-ingested picks, so the error budget is consistent end to end — with one exception: **OMP picks follow the analysts' quality digits, each digit acting on its own phase**: P 0.05 s (digit 0–1) or 0.10 s (2–3), S 0.15 s (0–2) or 0.30 s (3), digit 4 drops that phase only (P = 4 with P-SEC 0.00 means "no P pick", the S of the line stays valid — M. Sylvander), a missing or off-scale digit gets the largest kept value, and a missing time drops that phase only. Lines with P = 9 and station LARF are S−P pairs (`*`), written only when both phases are kept. Until the final campaign OMP gave 0.05/0.10 s to P and S alike, S ≥ 3 also degraded the P, and P = 4 dropped the whole line (41 847 valid S lost).

#### .obs format

Each event occupies one block separated by a blank line:

```
# YYYY MM DD HH MM SS.ss  Lat  Lon  Dep  Mag  MagType  Author  Nph  ErrH  ErrV  Gap  RMS
STA.CODE  INS  CMP  ONSET  PHASE  DIR  YYYYMMDD  HHMM  S.MS  Err  ErrMag  Coda  Amp  Period  # Phase  Chan  Origin  PGV
...
```

The file starts with three `###` header lines. Unknown values are written `None`. There is one line per station **and phase**. `Err` is the error type (`GAU`), `ErrMag` the uncertainty in seconds. LDG and OMP picks have no network code (`.STA`) until stage 3, which also adds a `PUBLIC_ID PYRENEES_%06d` line under each event line of `GLOBAL.obs`.

---

### 3. Catalog Harmonization

**Script:** `build_global_bulletin.py`  
**Module:** `global_obs/`

> ⚠️ **Run it from the project folder, in your own terminal.** The magnitude models and `obs/STATS/` are relative paths: started from elsewhere, step 3 finds no model and leaves the magnitudes unconverted, with only a warning in the log. Steps 4 and 7 go through `conda run -n pygmt_env python`; if that resolves to another environment (it does in Claude Code's shell), step 4 stops the script after steps 1 and 3 have already rewritten the bulletins, and stage 2 has to be run again. To check beforehand: `conda run -n pygmt_env python -c "import pygmt"`.

Runs the following steps in sequence:

| Step | Module | Function | Description |
|------|--------|----------|-------------|
| 1 | `remap_picks_to_unified_codes.py` | `remap_picks_to_unified_codes()` | Associates picks with unified station codes from global inventory; picks with no match are removed |
| 2 | `generate_magnitude_models.py` | `convert_magnitudes()` | Builds piecewise linear regression models (breakpoint at M=2; ODR above, constrained least squares below): MLv RESIF, mb_Lg IGN, ML ICGC → ML LDG |
| 3 | `apply_magnitude_models.py` | `apply_magnitude_models()` | Applies the models to the RESIF, IGN and ICGC bulletins; LDG and OMP magnitudes are left unchanged |
| 4 | `filter_events_by_aoi.py` | `filter_events_by_aoi()` | Removes events outside the area of interest |
| 5 | `fuse_bulletins.py` | `find_and_merge_doubles()` | Deduplicates each source catalog individually before fusion |
| 6 | `fuse_bulletins.py` | `fuse_bulletins()` | Matches and merges all cleaned catalogs into `GLOBAL.obs` |
| 7 | `plot_global_catalog_map.py` | `plot_global_catalog_map()` | Generates a map of the merged catalog |

**Matching thresholds (step 6 fusion):** strict ≤15 km / ≤2 s / ≤1.5 mag units (ML–ML pairs); loose ≤50 km / ≤30 s, confirmed by ≥1 shared P-phase pick (same station, Δt ≤ 1 s).

**How a merged event is built.** When events from several sources match, latitude, longitude and depth are taken from the **first** source that has them — which is RESIF whenever it contributes, since it is the main bulletin — while the magnitude becomes the **mean** of the ML values of the contributing sources, after conversion (a duration magnitude, LDG's `MD`, is left out of it). The picks of all sources are pooled, then de-duplicated by (unified station code, phase), keeping the **first** occurrence; 389 841 pick lines are removed this way, so the rule decides the arrival time of a large fraction of the catalog. `PUBLIC_ID PYRENEES_%06d` is assigned here, in chronological order, and is the join key of every later stage — note it is a *position in a list*, not a content hash, so re-running the fusion with one event inserted renumbers everything after it.

> ⚠️ **`build_global_bulletin.py` must not be re-run on already-processed bulletins.** Step 1 rewrites `obs/*.obs` **in place** and is not idempotent: on a second run it parses the already-substituted code (`FR.0041` → station name `0041`), finds no inventory match, and **deletes the pick**. Remap and fusion take the six source bulletins as an explicit list (`_source_catalogs` in `build_global_bulletin.py`, whose order is also the fusion order), so the outputs of later stages left in `obs/` are never touched — but the six themselves must come fresh from stage 2.

> ⚠️ **Step 5 is interactive.** `find_and_merge_doubles` runs once per source catalog (six times) and asks for a decision on each group of events within 1 s and 50 km of each other; only pairs within 0.15 s and 10 km are merged automatically. Merges are logged with the kept and dropped `BulletinID`s, which are line numbers in the bulletin at that moment, not source event IDs; a "keep all" answer is logged by group number only.

Note also that `_remove_magnitudes_under_1` is **commented out** (`fuse_bulletins.py:979`) even though `fuse_bulletins`'s own docstring still advertises the ML 1.0 cut; 34.3 % of `GLOBAL.obs` lies below magnitude 1.0.

**Outputs:**
- `obs/GLOBAL.obs` — unified catalog: **57 849 events / 1 339 727 picks** (18 076 cross-source duplicates merged), 796 756 picks once stage 4 has removed those beyond 80 km
- `obs/MAPS/` — one map per source bulletin after the area filter, plus `GLOBAL.pdf`
- `obs/STATS/` — comparison figures and matched values of RESIF against ICGC, IGN and LDG
- `mag_model/` — serialized magnitude models. The fitted relations, and how well they fit:

| Model | M ≥ 2 | R² | M < 2 | R² | pairs |
|---|---|---|---|---|---|
| `MLv RESIF` → ML LDG | `y = 1.118x + 0.089` | 0.624 | `y = 0.762x + 0.800` | 0.511 | 3 201 |
| `mb_Lg IGN` → ML LDG | `y = 1.147x − 0.197` | 0.762 | `y = 0.802x + 0.493` | **0.343** | 3 101 |
| `ML ICGC` → ML LDG | `y = 0.811x + 0.981` | 0.767 | `y = 0.687x + 1.230` | 0.734 | 2 069 |

Events are paired for the fit at a deliberately strict 10 km / 2 s — tighter in distance than the fusion's strict 15 km / 2 s and far tighter than its loose 50 km / 30 s, since a regression is corrupted by a single bad pair far more than a catalog merge is. Two properties are worth knowing: every low-magnitude branch has a lower R² than its high-magnitude counterpart, but this does not make small magnitudes less accurate — the scatter of the residuals is similar on both sides (October 2026 pairs, standard deviation below / above M = 2: 0.26 / 0.27 for RESIF, 0.24 / 0.21 for IGN, 0.19 / 0.19 for ICGC); and the two branches use **different estimators** — orthogonal distance regression above M = 2, but ordinary least squares under a continuity constraint below it, which ignores the error in x. The ICGC model above is fitted on magnitudes read with their sign; the one of October 2026 was not (see [§2](#2-catalog-fetching--conversion)). The models are applied as point estimates with no uncertainty propagated.

---

### 4. Earthquake Relocation (NonLinLoc)

The study area is too large for a single NLL run, so it is divided into **6 geographic zones**. Each zone is processed independently — up to **3 zones run concurrently** — then results are merged.

**Script:** `run_NLL.py`

**Binaries.** `NLL_run/run_zone.py` and `NLL_run/run_ssst.py` call a **locally patched NonLinLoc 7.1.05** by absolute path (`_NLL_BIN`, `../NonLinLoc_fixed/src/bin`), not the official build. Its patches make `*` picks (no reliable absolute time) constrain a location only through their S−P, speed up NLLoc and Loc2ssst, weight stations by density and derive each event's random seed from its `PUBLIC_ID`. The first and the last two change the locations, so the official build does not reproduce this catalog. The October 2026 run had only the first. See `README_TEMPORARY.md` and `README_PATCHES.md` in that folder.

The run keeps the Mac awake (`caffeinate -i`, released automatically when the process ends); pass `--decaff` to let it idle-sleep. Closing the lid still sleeps a laptop, which pauses the run until wake. The same applies to `run_SSST.py`.

#### The NonLinLoc control file

`NLL_run/generate_regional_runfiles.py:328-382` writes the entire control file as hardcoded literals. These values condition every hypocentre in the catalog, so they are recorded here. The velocity model is **`Pyrenees_1D`, after Souriau & Pauchet (1998)**:

| Statement | Value | |
|---|---|---|
| `TRANS` | `LAMBERT WGS-84 <lat_sw> <lon_sw> 42 44 0.0` | Lambert conformal conic, standard parallels bracketing the range; origin per zone |
| `VGGRID` / `LOCGRID` | **0.05 km spacing**, top at **−3 km**; `LOCGRID` has `nz = 761` → bottom at **35 km** (`VGGRID` is a 2-D 9000 × 800 grid, to ~37 km) | −3 km encloses the summit stations; 35 km sits just below the Moho of the model |
| `LAYER` ×5 | 0.0 → 5.50/3.20 · 1 → 5.60/3.26 · 4 → 6.10/3.55 · 11 → 6.40/3.72 · 34 → 8.00/4.50 km/s, Vp/Vs ≈ 1.72 (1.78 below 34 km), no gradients | **`Pyrenees_1D`, from Souriau & Pauchet (1998).** 1-D and identical in all six zones. The S velocities serve only the SSST stage; here S times are the P times × 1.72 (`LOCMETH`), as only P grids are built. The nodes down to 11 km are copied in the Pyrocko `.nd` files of `temp_picks/models/` for the pick-association bands, which on purpose join them by gradients and have no 34 km layer; nothing checks that the shared nodes stay in sync |
| `LOCSEARCH` | `OCT 50 50 5 0.001 50000 5000 1 0` | oct-tree; 50 000 cells evaluated; the 5 000 points drawn from them populate the `.scat` clouds the PDF metrics are computed from |
| `LOCMETH` | `EDT_OT_WT 9999 4 -1 -1 1.72 145 -1.0 0` | Equal Differential Time — robust to outlier picks, which suits a five-agency merge. **Minimum 4 phases**, i.e. a formally determined solution with no redundancy; such events are located and judged later by the PDF metrics rather than rejected here |
| `LOCGAU` / `LOCGAU2` | `0.05 0.0` / `0.01 0.01 2.0` | model error comparable in size to the pick error |
| `LOCQUAL2ERR` | `0.05 0.15 0.05 0.15 99999.9` | does **not** set the pick errors: NLLoc uses the error written on each pick line (0.05 s P / 0.15 s S, OMP also 0.10 / 0.30). The table only turns that error into the quality digit of the output |
| `LOCPHASEID` | `P → P p G PN PG` · `S → S s G SN SG` | maps `Pn` onto the first-arrival P grid. In this model `Pn` arrives first only beyond ~150 km, so within the 80 km cut a true `Pn` pick is compared with a crustal arrival. `G` appears in **both** lines, which cannot be correct |
| `CONTROL` | `1 54321` | fixed base seed; the patched NLLoc adds a hash of the event's `PUBLIC_ID`, so the same input files give the same result, but renumbering the events changes their seeds |

Grids are extended **100 km beyond the zone box** on each side, so that stations out to the 80 km pick limit fall inside them.

#### What this stage removes

Two large reductions happen here, neither of them previously recorded:

- **Picks from stations more than 80 km from the event are discarded** — **542 971 of 1 339 727, or 40.5 %**. The cut keeps the inversion inside the range where crustal arrivals (Pg/Sg) are the first arrivals in the 1-D model, and sharpens depth resolution, since distant arrivals constrain depth barely at all while still pulling the epicentre. `filter_distant_picks` rewrites `obs/GLOBAL.obs` in place but is idempotent (a second run removes 0).
- **The six zone boxes do not cover the catalog.** Their union admits 52 341 of 57 849 events, so **5 508 events — 9.5 % — fall outside every zone and are silently never relocated**: nothing west of −2.00° or east of 3.50°, and in the west only latitudes 42.50–43.50. A further 8 507 events fall inside two zones and are located twice (the duplicate resolved by lowest `pdfVolume`), and 649 more enter a zone but yield no solution (642 of them have fewer than 4 picks). **In total 6 157 events, 10.6 % of `GLOBAL.obs`, are absent from `RESULT/NLL_result.csv`.**

| Zone | Latitude | Longitude | Events |
|---|---|---|---|
| 1 | 42.50 – 43.50 | −2.00 – −0.75 | 11 824 |
| 2 | 42.50 – 43.25 | −1.00 – 0.50 | 23 331 |
| 3 | 42.00 – 43.25 | 0.25 – 1.00 | 5 971 |
| 4 | 42.00 – 43.00 | 0.75 – 2.25 | 14 078 |
| 5 | 42.00 – 43.00 | 2.00 – 3.50 | 4 704 |
| 6 | 42.75 – 43.75 | 2.25 – 3.50 | 940 |

Neighbouring zones overlap by 0.25° on purpose (in longitude; in latitude between zones 5 and 6): an event near a boundary is located twice, with the same picks and stations but in two grids and with two sets of second-pass station delays, and the tighter of the two PDFs wins.

For each zone:

1. **First pass.** Calls `NLL_run/generate_regional_runfiles.py` → `generate_run()`:
   - Generates `obs/GLOBAL_<N>.obs` (regional subset, with far picks removed — done once globally before any zone starts)
   - Generates `stations/GTSRCE_<N>.txt` (station list)
   - Generates `run/nll/run_<N>_DELAYS.in` (NLL configuration file)

   NLL is then launched automatically via `NLL_run/run_zone.py`, which runs Vel2Grid → Grid2Time → NLLoc in sequence. Before the first pass it logs a warning if less than 5 GB is free on the output filesystem (it does not stop). After each step it scans the subprocess output for fatal disk/memory errors (which NLL programs can otherwise report as a silent exit code 0). An error stops that zone; the other zones, queued ones included, still run to the end, then `run_NLL.py` exits with the error, before the merge. Console log lines are prefixed with the zone label (e.g. `[zone 3]`) since multiple zones may log concurrently.
   - Cleans up `.hdr` files left by NLL in the `run/nll_loc/GLOBAL_<N>/` folder.

2. **Second (corrections) pass.** Calls `NLL_run/append_station_delays.py` → `append_station_delays()` to read per-station average residuals (LOCDELAY entries) from the first pass and append qualifying station delay corrections to a second-pass run file `run/nll/run_<N>_NLL.in`. NLLoc is then launched automatically via `NLL_run/run_zone.py` with `--corrections-pass` (Vel2Grid and Grid2Time are skipped since the grids are already built).
   - Cleans up `.hdr` files left by NLL in the `run/nll_loc/GLOBAL_<N>/` folder again, right after this zone's second pass, and deletes the zone's travel-time grids (`run/nll_time/Pyrenees_<N>/`) — nothing reads them after the second pass and they dominate disk usage. This per-zone cleanup keeps at most a few zones' worth on disk at a time instead of waiting for all 6 zones to finish.

`generate_run()` and `append_station_delays()` reconfigure a shared logger on every call, which isn't safe if two zones call them at the same instant, so `run_NLL.py` serializes just those two (fast, non-NLL) calls behind a lock; the slow NLL subprocess runs themselves are not serialized and run fully in parallel across zones.

#### Diagnostic — `NLL_run/export_locdelay_info.py`

Called automatically by `run_NLL.py` once all zones have completed both passes. Reads the LOCDELAY station corrections from all second-pass run files and exports them to `run/nll/locdelays/locdelay_summary.txt`, keeping only entries with |residual| > 0.3 s. Useful for identifying stations with systematically biased travel-time residuals.

---

### 5. Post-relocation Processing

**Script:** `run_NLL.py` (runs after all 6 zones complete)
**Modules:** `NLL_run/merge_regional_results.py`, `NLL_run/match_pre_post_relocation.py`

1. Reads the 6 per-zone NLL CSV summaries (`run/nll_loc/GLOBAL_<N>/GLOBAL_<N>.obs.sum.grid0.loc.csv`), drops the rows with no hypocentre or a zero `pdfVolume` (a degenerate PDF that would always win the next step), deduplicates events that appear in multiple overlapping zones (kept: lowest `pdfVolume`), and writes → `RESULT/NLL_result.csv`. True horizontal/vertical errors (`true_erh` / `true_erz`) are derived from the 3-D confidence ellipsoid, rescaled to DOF-appropriate one-sigma (p = 0.6827) confidence factors: `true_erz` is a 1-DOF marginal standard deviation, `true_erh` is a 2-DOF horizontal error ellipse reduced to the geometric mean of its semi-axes. `ellipsoidVolume` (4/3·π·Len1·Len2·Len3) is also written, so the Gaussian ellipsoid volume can be compared directly against `pdfVolume`, NLLoc's OCT-tree-integrated PDF volume — the two diverge for non-Gaussian events.
2. Rematches relocated events back to `obs/GLOBAL.obs` via the `publicId` field to recover metadata absent from NLL output (magnitude, pick details, etc.).
3. Saves matched events → `obs/NLL_result.obs`

#### Which hypocentre the catalog reports

A NonLinLoc location is a probability density, not a point, and NLLoc offers two ways to collapse it: the **maximum-likelihood** point (the mode of the PDF) and the **expectation** (its mean). This catalog reports the expectation, at both the NLL and the SSST stage, via `LOCHYPOUT ... SAVE_NLLOC_EXPECTATION`.

The reason is a consistency requirement rather than a preference. The uncertainty the catalog publishes — NLLoc's covariance, its confidence ellipsoid, and the `true_erh` / `true_erz` derived from them above — is a **second moment about the expectation**. Quoting it next to the mode therefore attached an error ellipsoid to a point that ellipsoid was not centred on. The same break ran through the quality control: `pdf_metrics.py` measures `C68` on samples whitened about their own mean, so the one metric that decides whether an event is usable was testing an ellipsoid around a location the catalog did not publish. It now tests the published one.

`SAVE_NLLOC_EXPECTATION` is not a relabelling of coordinates. NLLoc re-solves the event at the expectation: it re-reads every arrival's travel time from the time grids at the new point and recomputes the **origin time, the RMS, the per-pick residuals**, then redoes the azimuthal gap and the station distances. That is what makes the fix possible at all — the origin time is analytically marginalised out of the spatial PDF, so no post-processing of the output files could have produced a matching one.

How much it matters, measured over the previous maximum-likelihood catalog (46 224 events):

| | median | p90 | max |
|---|---|---|---|
| horizontal mode→mean offset | 0.12 km | 1.72 km | 88.9 km |
| depth offset | 0.26 km | 2.72 km | 31.0 km |

Small for most events, and that is the point: where the PDF is close to Gaussian the two estimates agree and the choice is immaterial. They separate where it is not — `dh / true_erh` against the former Ψ = exp(−J) (negentropy, removed since) gave Spearman ρ = **−0.59**, so the mode drifts furthest from the mean, relative to the quoted error, precisely on the events whose PDF is least Gaussian and whose mode therefore means least.

The sharpest case is the top of the search grid, at −3 km. **789 events sat pinned exactly on that boundary**, and 3 116 fell in the −4..−2 km bin: an argmax over a truncated grid piles up against the edge, because the single highest cell can be the last one before the grid stops. No expectation is pinned there — the mean integrates over the whole density instead of picking its peak — and the bin drops to 816, with events placed above sea level falling from 14.1 % to 8.9 %. For a catalog built to study shallow seismicity, that spike was an artefact of the estimator, not a result.

Nothing is discarded. The maximum-likelihood solution is written to each `.hyp` as a `MAXIMUM_LIKELIHOOD` line — verified bit-identical to what a maximum-likelihood run reports — and recovered into the merged CSV as `maxlike_latitude` / `maxlike_longitude` / `maxlike_depth` / `maxlike_ot_sec`, then published as a second origin in `FINAL.xml`. The scatter clouds are byte-identical either way, so every PDF metric is unaffected. The cost is ~25 % of NLLoc wall clock.

---

### 6. External Pick Ingestion (temp_picks)

**Script:** `add_temp_picks.py`
**Modules:** `temp_picks/`

Sits between the NLL and SSST relocation stages: a self-contained sub-pipeline for ingesting picks from external sources into `obs/NLL_result.obs`, producing `obs/NLL_result_augmented.obs` (the input of `run_SSST.py`). **This stage is required, not optional** — its output is the default input of `run_SSST.py`. The root-level script **`add_temp_picks.py`** orchestrates steps 1–6 automatically; only steps 1 and 2 are skipped when their output already exists.

It runs *between* the two relocations because the association test needs an event location to predict a travel time against: the NLL pass produces locations good enough to associate new picks, and the SSST pass then exploits them.

**Eleven external datasets** are ingested in a fixed order, and the order encodes a precedence — the two analyst bulletins, SANIMS (`TEMP_QML`) and SISCAN (`TEMP_SIS`), come first, and `TEMP_STB` sources come after `TEMP_OMP` so that the per-event `(station, phase)` de-duplication silently drops whatever they duplicate. Each source is matched against the *previous* output, which is what makes that work. The stage **can be re-run**: it always starts again from `obs/NLL_result.obs`, which it never modifies, and overwrites `NLL_result_augmented.obs`. After an interruption it must be, since the file left behind lacks the later sources. The QC figure of step 2 is only redrawn if deleted first.

**SISCAN** (`TEMP_SIS`) is read from `temp_picks/all_picks/SISCAN/siscan_catalog.xml`, the QuakeML export of the University of Oviedo SEISAN bulletin (SISCAN/MISTERIOS experiments, 2014-07 → 2020-12, 740 events; Olivar-Castaño et al. 2026). More than half of its 22 761 `<pick>` elements are amplitude times (`IAML`, `APGA`, `I`, `E`, `AMP`): only P/Pg/Pn and S/Sg/Sn are kept, 9 460 picks once the SEISAN weights above 3 are dropped. The weight sets the uncertainty: 0–1 (blank = 0) → 0.05 s P / 0.15 s S, 2–3 → 0.10 s P / 0.30 s S. The file gives no network, so the converter supplies it (`_SIS_NETWORKS`) and requires a match: `SC01`–`SC15` are also PISCO nodes (network `24`), 200–400 km away.

The last, **`Pamplona_PN_picks.txt`** (`TEMP_RSB`, prob ≥ 0.5), is not produced here: it is written into `temp_picks/pick_files/` by the sibling project `../PhaseNet_Pamplona` (`python main.py export`), PhaseNet picks for the Pamplona region incl. the YK temporary stations (C015–C018, F001–F003, Oct–Dec 2020). It comes **last**, so it only fills `(station, phase)` slots no other source filled, and it must exist before `add_temp_picks.py` runs. So must `pick_files/viehla_final.obs` (`TEMP_OBS`), a hand-placed copy of `temp_picks/all_picks/viehla_final.obs`.

`pick_files/merged_other.txt` (`TEMP_OTH`) is **assembled by hand, not by code**: the plain concatenation of the HYPO71 phase files in `temp_picks/all_picks/PICKS_MATTHIEU/`, in the order argeles, data_bigorre_naturels, nat_pisco, stryde, spf, maupasacq_seismotech_reprocessed (CR stripped). In HYPO71 both the P and the S seconds count from the card's HH:MM and may exceed 60. Until 2026-10-14 the converter read the S as an offset from the P, which put every `TEMP_OTH` S late by its line's P second, and `merged_other.txt` was built from a reformatted `maupasacq.txt` that had carried P seconds ≥ 60 into the next minute without adjusting the S (5 950 S picks 60 s late; that copy is deleted). A `TEMP_OTH` line whose P is quality 4 is dropped whole, S included.

Measured across the eleven sources, for 32.8 M input picks:

| Outcome | Picks |
|---|---|
| **Added** | **302 001** (733 721 → 1 035 722, +41.2 %) |
| Skipped — no bulletin event within 60 s | 31 881 512 |
| Skipped — duplicate `(station, phase)` on the event | 430 370 |
| Skipped — travel time outside the theoretical band | 165 778 |
| Skipped — station more than 80 km from the event | 38 706 |
| Skipped — ambiguous, several events matched | 2 046 |
| Dropped — `*` pick without its S−P partner | 56 |
| Skipped — station not in inventory | 0 (such picks were already dropped by step 5: 10.9 M in the pyrope dataset alone, from 43 `PY*`/`PE*` stations) |

The 99 % rejection rate is expected and is the point: these are **continuous PhaseNet detection streams**, not curated bulletins, so the stage is an association problem rather than a merge. Ambiguous picks are **discarded rather than guessed** — a wrong association would inject a false arrival into the SSST relocation and corrupt both the hypocentre and the station correction derived from it, whereas a discarded pick costs only information.

**Added picks are limited to 80 km from the event**, like the bulletin picks (`MAX_DISTANCE_KM` in `NLL_run/filter_distant_picks.py`). Until 2026-12-27 only the 100 km end of the travel-time table limited them: 32 751 of the 331 618 picks added by the 2026-10-23 run (made after `ssst_run1`, never relocated with SSST) were beyond 80 km.

**Some added picks are used only through their S−P.** The picks of `OMP-picks.pq`, from stations whose clocks can be off, and the `TEMP_OTH` lines with P quality 9 are written with instrument `*`: NonLinLoc does not use their absolute time. `match_picks.py` drops an added `*` pick that has no `*` partner of the other phase at the same station.

Added picks receive the project's standard **0.05 s P / 0.15 s S** (`TEMP_OTH` and `TEMP_SIS` excepted, whose quality digits or weights double it), i.e. machine picks are given the same declared precision as an analyst's manual reading. The `phase_score` is available and is *not* used to modulate that.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `build_theoretical_tables.py` | Uses Pyrocko's `cake` CLI to compute P/S travel-time envelopes across ±5% velocity models and source depths of 0 and 30 km, for epicentral distances 0–100 km → `tables_Pyr.csv`. The model takes its **nodes from the one NonLinLoc uses**, as `.nd` files, but joins them by linear gradients (constant below 11 km, no Moho) where NonLinLoc has constant layers: the bands differ by up to ~0.3 s (P) and ~0.55 s (S); expressing the tolerance as a velocity envelope rather than a fixed time window makes it grow with distance, as travel-time model error actually does |
| 2 | `plot_travel_times.py` | QC figure: overlays all observed (distance, travel time) picks from a bulletin on top of the theoretical P/S bands. Skipped if the figure already exists. Also usable as a standalone script. |
| 3 | `merge_omp_picks.py` | Merges all yearly OMP/PhaseNet CSV files from `picks_OMP/` subdirectories → `pick_files/merged_omp.csv`. Station `SMC` and year `2026` are excluded by default; configurable via `--drop-years`. Rows with a PhaseNet `phase_score` below 0.5 (default) are dropped. |
| 4 | `merge_pyrenees_picks.py` | Concatenates RaspberryShake/PhaseNet `.txt` files from `picks_station_pyrenees/` and `picks_station_pyrenees2/` → `pick_files/merged_pyrenees.txt` and `pick_files/merged_pyrenees2.txt`. Lines with a `prob=` value below 0.5 (default) are dropped. |
| 5 | `convert_picks.py` | Converts external pick files to the project's `.obs` pick line format; maps short station names to internal codes via `GLOBAL_code_map.txt`, preferring the entries of the pick's network when the format carries one (`TEMP_RSB`, `TEMP_OMP`, `TEMP_STB`, `TEMP_QML`; all entries of that name if none matches) and requiring it for `TEMP_SIS` — short names such as `C015` are reused by YK 2020 and YS 2021 —, then by validity epoch compared at day granularity (the last entry if none fits, logged). Supports formats `TEMP_OBS`, `TEMP_RSB`, `TEMP_OMP`, `TEMP_OTH`, `TEMP_STB`, `TEMP_QML` and `TEMP_SIS`; new formats are added as handler functions. `TEMP_STB` (Strasbourg/RENASS-OMP picks, `temp_picks/all_picks/PICKS_MARC/`) reads directories of parquet files instead of a single text file, and drops picks below a `phase_score` threshold (default 0.5). Unresolved stations are reported as an end-of-run summary. |
| 6 | `match_picks.py` | For each converted pick, finds candidate events within a 60 s origin-time window, filters by theoretical travel-time residual (±0.1 s P, ±0.3 s S, plus ±2.5 s t0-error margin), drops the picks more than 80 km from the event, and appends matched picks to the bulletin. Chains against `obs/NLL_result.obs` → `obs/NLL_result_augmented.obs`. Runs `sort_picks` automatically on the output. |
| — | `sort_picks.py` | Sorts all pick lines within each event block by ascending arrival time. Invoked automatically by step 6; also usable as a standalone script on any bulletin. |

---

### 7. SSST Relocation

**Script:** `run_SSST.py`
**Modules:** `NLL_run/generate_ssst_runfiles.py`, `NLL_run/reformate_obs.py`, `NLL_run/run_ssst.py`

Final relocation stage, run **after** `run_NLL.py` and `add_temp_picks.py`. It relocates the augmented catalog (`obs/NLL_result_augmented.obs`) with **Source-Specific Station Terms** (NonLinLoc's `Loc2ssst`): instead of the single static `LOCDELAY` correction per station of the NLL stage, each station/phase gets a 3-D correction grid, smoothed with a characteristic distance that shrinks over iterations (`CHAR_DISTS`, default `[9999, 50, 15, 5]` km — the first, huge value is equivalent to static terms; the 15 Oct 2026 run also had a last iteration at 1 km, dropped for the final catalog). Each iteration relocates the catalog with the previous iteration's corrected travel-time grids, then recomputes the corrections from the new residuals; a final NLLoc-only pass relocates the catalog with the last grids (saving oct-tree and fmamp output).

Zones are processed **strictly sequentially** (Loc2ssst holds two full correction-grid buffers in RAM per instance), but everything inside a zone runs in parallel: the catalog is split round-robin across `NLLOC_CORES` concurrent NLLoc processes, and the station list across `LOC2SSST_CORES` concurrent Loc2ssst instances (a per-station split is exact — each station's correction depends only on its own residuals).

Per zone:

1. **`NLL_run/generate_ssst_runfiles.py`** — cuts the zone bulletin `obs/GLOBAL_<N>_SSST.obs` from the augmented catalog, writes `stations/GTSRCE_SSST_<N>.txt` (only the stations picked in the zone), and derives both control files from the NLL-stage `run/nll/run_<N>_DELAYS.in` (TRANS, LAYER, LOCGRID and the search and error parameters are reused verbatim, so the zone information entered in `run_NLL.py` stays the single source of truth; the travel-time grids are re-gridded from 0.05 to **0.1 km**, same extent, because NLLoc holds one grid per arrival in RAM): `run/ssst/run_<N>_NLL.in` (NLLoc) and `run/ssst/run_<N>_SSST.in` (Loc2ssst, with LSGRID/LSOUTGRID covering the horizontal LOCGRID extent at a coarse 1 km spacing, with 40 depth nodes from −3 to 36 km).
2. **`NLL_run/reformate_obs.py`** — splits the zone bulletin into one `.nlloc_obs` file per event in `obs/nlloc_obs/GLOBAL_<N>/` (named and headed by `publicId`, which NLLoc propagates into its output — the rematch key). It first deletes any `.nlloc_obs` left there by an earlier run: NLLoc locates every file in the folder, and a stale one would be rematched by a `publicId` the new fusion may have given to another event.
3. **`NLL_run/run_ssst.py`** — builds the initial **P and S** travel-time grids (`VpVs = -9.99`: real S grids, so S station terms are gridded independently; skipped when already present), then runs the iteration loop. Fails fast on any non-zero NLLoc/Loc2ssst exit, on fatal disk/memory errors in the subprocess logs, and on empty obs/grid globs. Supports partial campaigns and resuming (`--iteration-start` / `--iteration-stop`). It raises the open-file limit, and stops if it stays below 2 048 (then run `ulimit -n 20480` in the terminal and start again).
4. **Grid cleanup** — each iteration's input grid set (the initial grids at iteration 0) is deleted as soon as its Loc2ssst succeeds, so at most two sets are on disk; the last one is deleted when the zone is done, unless `--keep-grid` is given (to reuse the final SSST model). A partial campaign keeps its last set, with its symlinks materialized, as the resume input.

Once all zones are complete, the final-iteration CSVs feed the same chain as the NLL stage: `merge_regional_results.merge_bulletins` → `RESULT/SSST_result.csv` (zone-overlap duplicates resolved by lowest `pdfVolume`), then `match_pre_post_relocation.save_bulletin` rematching against `obs/NLL_result_augmented.obs` → `obs/SSST_result.obs`. **51 692 → 47 126 events**; of the 4 566 lost, 4 523 have fewer than the `LSPHSTAT` minimum of 6 phases (NLL needs 4) and 43 were moved outside every zone by the NLL stage.

`LSPHSTAT = [0.15, 6, 200.0, 0.3, 0.5, 10.0]` — RMS ≤ 0.15 s, ≥ 6 phases, gap ≤ 200°, P/S residual ≤ 0.3/0.5 s, ellipsoid `Len3` ≤ 10 km — selects which events *teach* the corrections, and is deliberately stricter than what *receives* them: a residual from a badly-located event measures the location error, not the velocity-model error. Its `NRdgsMin` doubles as the NLLoc min-phases threshold, read back out of the generated Loc2ssst control file so the two selections cannot drift apart. The selection widens as locations improve — 25 969 events admitted at iteration 0, 35 991 by the final relocation (events in two zones counted twice).

The SSST control files are derived from `run/nll/run_<N>_DELAYS.in`, the **first-pass** NLL file, so the NLL stage's static `LOCDELAY` corrections are deliberately not inherited: iteration 0 at L = 9999 km recomputes that same quantity from scratch, and keeping both would double-count. `LSGRID`/`LSOUTGRID` are re-gridded from the `LOCGRID` extent to a coarse **1 km** spacing, since Loc2ssst holds two full buffers in RAM per instance — and since the correction field is intrinsically smooth at the kernel scale, sampling it finer than the smallest `L` would add nothing.

Every SSST iteration reports the expectation, not only the final relocation — see [Which hypocentre the catalog reports](#which-hypocentre-the-catalog-reports). Loc2ssst builds its corrections from the residuals in the `.hyp` files, so this keeps the residuals it consumes consistent with the hypocentre the catalog goes on to publish.

#### Location-PDF quality metrics — `NLL_run/pdf_metrics.py`

Run automatically by `run_SSST.py` as its last step, once the merge and the rematch are done. It reads the per-event `.scat` scatter clouds of each zone's final SSST iteration, joins them to the merged catalog on `(source, publicId)`, rewrites `RESULT/SSST_result.csv` in place with six extra columns (`ellipsoidVolume`, `n_scat`, `C68`, `C68_sigma_n`, `Psi`, `eta`), and saves the diagnostic figures described below. Runtime is ~95 s for ~47 000 events.

The step is deliberately **non-fatal**: at that point the campaign's results are already written, so a metrics failure prints a warning instead of making a multi-hour run look like it failed. It is also idempotent — re-running replaces the columns rather than duplicating them — so it can be repeated standalone at any time, on any campaign.

The metrics exist to decide **which events' reported uncertainty can be trusted** (definitions: D4.2 v3, Sect. 3.2; thresholds in `NLL_run/quality_flags.py`):

- **C_68** (`C68`) — the fraction of the PDF samples inside the nominal one-sigma ellipsoid. `C_68 > 0.6827`: the quoted `ERH`/`ERZ` are **conservative**; `C_68 < 0.6827`: **over-confident**.
- **Ψ** (`Psi`), the **standardized coverage deviation** `(C_68 − 0.6827) / C68_sigma_n`. `C_68` cannot be read on its own: the ellipsoid is fitted to the very samples being tested, so even a Gaussian cloud scatters around 0.6827, and not binomially (0.013 simulated vs 0.021 binomial at n ≈ 479; 0.0039 simulated at the n = 5 000 of the final run). `C68_sigma_n` is that scatter, simulated from Gaussian clouds of the event's own sample count. **Flag: Ψ < −2.**
- **η** (`eta`), the **secondary-peak ratio**. The depth samples are smoothed into a density `f` (0.05 km bins, Gaussian kernel σ = 0.5 km, cut at 4σ); η is the height of the highest peak of `f` outside `[z − ERZ, z + ERZ]` (`z = expect_z`, `ERZ = true_erz`) divided by the height of the highest peak. η = 0: no peak outside; η = 1: the most likely depth itself lies outside. **Flag: η ≥ 0.10**, calibrated in the report by injecting secondary maxima.

> Both measure whether the reported uncertainty is **self-consistent**, not whether the location is **accurate**. Velocity-model error is a bias neither can see.

On the final run: 83 events with Ψ < −2 (0.2 %), 8 259 with η ≥ 0.10 (17.5 %, of which 1 018 with η = 1), 70 flagged by both. The 15 Oct 2026 run (D4.2 v3) had 129, 11 223 (24 %) and 53. The η flag follows the recording geometry (gap, arrivals, nearest station); the Ψ < −2 flag shows no such trend, being rare everywhere. The value of Ψ does follow it: Ψ is higher, i.e. the ellipsoid more conservative, with fewer arrivals (ρ = −0.77) and a larger gap (ρ = +0.58).

Earlier versions computed a negentropy `J`, an `exp(−J)` also named `Psi`, its null `J_null_p95` and a Hartigan dip test (`dip_*`). They are removed; a re-run drops these columns from an old CSV so the old `exp(−J)` can never be read as the new Ψ.

##### Diagnostic figures

The same run writes seven files (four PDFs, three HTML) to `complem_figures/pdf_metrics/`, which is what makes the statements above checkable rather than asserted. Plotting is wrapped in its own guard, so a failure there leaves the annotated CSV untouched; `--figures false` skips it entirely.

| File | Answers |
|------|---------|
| `<run>_metrics_vs_quality.pdf` | How do Ψ and η relate to the classical quality indicators? 2 metrics × depth, RMS, Nphs, Gap, Dist — hexbin density, median + IQR over equal-count bins of the indicator; Ψ row with its ±2 null band and the −2 flag, η row with the per-bin flag rate (right axis) |
| `<run>_error_vs_quality.pdf` | The inverse view: ERH/ERZ (log) against RMS, Gap, Nphs, Dist, Ψ, η (ρ and ρ \| Nphs), plus a box panel kept vs flagged (Ψ < −2 or η ≥ 0.10) |
| `<run>_gridmap.pdf` | Where in the Pyrenees is the reported uncertainty least trustworthy? Windowed lon/lat maps, 0.02° cells: median Ψ, Ψ flag rate, η flag rate |
| `<run>_gridmap_depth.pdf` | Does that pattern change with depth? The same maps split into depth quartiles, colour scale shared across the slices of a row |
| `<run>_voxels_<metric>.html` | Interactive lat/lon/depth cells (Plotly, self-contained); `<metric>` is `Psi` (median), `psi_flag` or `eta_flag` (flag rates) |

Ψ is already null-normalized per event, so the maps and the 1-D panels compare events with different sample counts on one scale; nothing is hardcoded from the near-constant `n_scat` of `ssst_run1`.

Latitude and longitude are deliberately absent from the 1-D grid: a 1-D latitude panel marginalizes over longitude and hides exactly the structure the maps are there to show.

**Test runs.** `python run_SSST.py --zones 6 --test-dir DIR` writes every output under `DIR`, which must lie outside the repository, and merges only the zones of that call; the repository is only read. `--bulletin FILE` replaces `obs/NLL_result_augmented.obs` as the input, in any mode.

**Run name.** `RUN_NAME` is `ssst_run2`; the October 2026 run is `ssst_run1` (`--run-name ssst_run1` makes the figure scripts read it). Give each new campaign its own name: nothing clears the old `loc_ssst_corr<i>/` folders, and the PDF metrics are read from the highest one.

The campaign configuration (`RUN_NAME`, `CHAR_DISTS`, `VPVS`, core counts, `LSPHSTAT` — whose `NRdgsMin` doubles as the NLLoc min-phases threshold, read back from the generated Loc2ssst control so the two selections cannot diverge) lives at the top of `run_SSST.py`. Per-zone run journals are written to `run/ssst/log/`; intermediate location outputs (`loc_ssst_corr<i>/`) are deletable after validation (each journal ends with the ready-to-paste commands), and the chunk directories of each iteration are deleted automatically after each merge.

---

### 8. Final Bulletin Export

`final_steps.py` — the last entry point, run once `run_SSST.py` has finished. Everything it needs already exists but is split across two files, each holding half the catalog:

| Input | Holds | Missing |
|-------|-------|---------|
| `obs/SSST_result.obs` | magnitudes, all 1 016 098 phase picks | numbers rounded to the header's display precision |
| `RESULT/SSST_result.csv` | full-precision hypocentres, confidence ellipsoid, PDF quality metrics | magnitude, picks |

The stage merges them on `publicId` (1:1 across 47 126 events) into **`RESULT/FINAL.xml`**, a QuakeML 1.2 bulletin — the first output of this project in a format readable outside it. Hypocentres, uncertainties and quality come from the CSV at full precision; the `.obs` supplies only the magnitude and the picks. Runtime ~5 min, peak ~3.4 GB RAM, ~0.91 GB output.

Every event is exported, each carrying a boolean **`pyr:usable`** flag plus the metrics behind it, so a consumer can filter without recomputing anything and can re-tune the cut without rerunning the stage.

```
usable = Ψ ≥ −2   and   η < 0.10   and   RMS ≤ 1 s   and   metrics present
```

This flags 8 289 events (17.6 %): 8 259 `eta_secondary_peak`, 83 `psi_overconfident` and 74 `high_rms`, some for several reasons (the 15 Oct 2026 run had 11 299, without the RMS limit); events missing any of `n_scat`, Ψ or η are `no_pdf_metrics`. The RMS limit (`high_rms`) was added on 30 December 2026: Ψ and η only describe the shape of the PDF, and 17 of that run's 74 events above 1 s passed both, up to 48.9 s. The reason string is exported alongside the flag. The thresholds come from `NLL_run/quality_flags.py`, shared with `pdf_metrics.py` and the figure scripts. A Ψ or η flag does not by itself exclude an event: it says the reported uncertainties alone may not describe its location well (report, Sect. 3.2), so `pyr:usable` is a filter for uses that rely on those uncertainties, such as DL labels.

Station codes are resolved back to real network/station names: the picks carry the project's unified code (`FR.0041`), which is matched against `alternate_code` in `GLOBAL_inventory.xml` and resolved by the pick's own date. 84 codes cover more than one station (near-duplicates merged within 20 m). The date is applied first: only the stations whose epoch covers the pick are candidates, so a 2015 pick is not named after a station installed in 2019. When several cover it, the winner is the one the merge itself would keep — `station_priority()` from [§1](#1-station-inventory-fusion), so the permanent network wins and the **`XX` placeholder loses last**. Both matter: 68 of the 84 codes hold stations with overlapping epochs, and the date alone settled about 79 % of the picks on multi-station codes, the ranking the other ~32 300, on 48 codes. The log names only the codes with several stations spanning all time, currently `FR.0013` → `FR.MTHF`, not all 48. For 20 codes (~5 900 picks) the name printed here and the member GTSRCE took coordinates from are different stations of the same group. Each sits within 20 m of another member of its group.

Resolution is a judgement, so it is never destructive. Every pick keeps its unified code in `pyr:unifiedCode`, and whenever the code covers more than one station the **stations that were not chosen are exported too**, in `pyr:alternateStations` — including those whose epoch does not cover the pick, since an epoch that excludes a real pick is itself a sign the metadata may be wrong. The stations behind one unified code sit next to each other, so if the resolved label turns out to be wrong, those are exactly the places to fetch waveforms from instead. This affects ~15 % of picks (150 716 on multi-station codes).

#### QuakeML output

Standard QuakeML carries the hypocentre, the `OriginQuality`, the `OriginUncertainty` with its full `ConfidenceEllipsoid`, the magnitude, and one `Pick` + `Arrival` per phase.

Each event carries **two origins**, which QuakeML supports directly. The preferred one — the one `preferredOriginID` points at, and the only one most consumers will ever look at — is the PDF expectation, and it holds everything: the origin time, the quality, the uncertainty and the arrivals. The maximum-likelihood hypocentre is the second origin, at `smi:pyrenees/origin/<publicId>/maxlike`, carrying only its coordinates and its own origin time. The two are told apart by `pyr:locationEstimator`, `"expectation"` or `"maximum_likelihood"`.

The second origin is deliberately bare. Under `SAVE_NLLOC_EXPECTATION` the RMS, the azimuthal gap, the station distances and the confidence ellipsoid are all evaluated at the expectation, and the ellipsoid is a moment about it; copying them onto the maximum-likelihood origin would recreate exactly the mismatch described in [Which hypocentre the catalog reports](#which-hypocentre-the-catalog-reports). A consumer who wants the mode gets the mode, and is not handed an error bar that belongs to a different point.

Everything QuakeML has no element for goes into a custom namespace, `http://shallow-depth-dl-catalog/quakeml/1.0`, carried by the prefix **`pyr`** (for Pyrenees). This is not decoration: QuakeML 1.2's schema is closed, so a bare `<usable>` element inside the standard namespace would make the file invalid. Foreign namespaces are skipped under lax processing, which is how `FINAL.xml` validates against the QuakeML 1.2 schema while carrying fields the standard has never heard of. The prefix itself is cosmetic — consumers match on the URI — and the URI is an identifier, not a resolvable address.

| Level | Field | Meaning |
|-------|-------|---------|
| event | `usable` | `true` / `false` — the rule above |
| event | `rejectReason` | `''`, or `psi_overconfident` / `eta_secondary_peak` / `high_rms` / `no_pdf_metrics`, comma-joined |
| event | `Psi`, `eta` | standardized coverage deviation and secondary-peak ratio, the two measures the rule uses |
| event | `C68`, `C68SigmaN`, `nScat` | the raw coverage, its per-event Gaussian null scatter, and the sample count backing it |
| event | `publicId`, `sourceZone` | the catalog's join key, and which NLL zone won the dedup |
| origin | `locationEstimator` | `expectation` (preferred origin) or `maximum_likelihood` (secondary) |
| origin | `pdfVolume`, `ellipsoidVolume` | the two volume measures, for direct comparison |
| origin | `ellipsoidAz1` … `ellipsoidLen3` | the raw NLLoc ellipsoid columns, so the QuakeML conversion stays auditable |
| pick | `unifiedCode` | the project's internal station code, before resolution |
| pick | `alternateStations` | the other real stations sharing that unified code, comma-joined — fallbacks for waveform retrieval; absent when the code maps to one station |
| pick | `pickOrigin` | provenance: `OMP`, `FDSN`, `LDG`, `IGN`, `ICGC`, `TEMP_*` |
| pick | `relativeTiming` | `true` when NLLoc used the pick via S−P relative timing (the `*` flag), not its absolute time |

#### Which file to read

`read_events('RESULT/FINAL.xml')` loads the whole catalog in one call — measured on the August 2026 export, 46 224 events in 255 s, zero warnings, every field surviving the round trip — **but it peaks at ~15 GB of RAM**, because 46 224 events and 1 001 095 picks become roughly two million Python objects, each with a registered `ResourceIdentifier`. Measured per object: 12.5 KB per pick+arrival and 55.8 KB per event, so **the picks are 83 % of the cost**.

The stage therefore writes the same catalog three ways. They are redundant on purpose: pick whichever matches what you are doing.

| File | Holds | Size | `read_events` cost (August 2026) |
|------|-------|------|--------------------|
| `FINAL.xml` | everything, one file | 908 MB | 15.1 GB / 255 s |
| `FINAL_catalog.xml` | all 47 126 events, **no picks or arrivals** | 200 MB | 2.5 GB / 33 s |
| `FINAL_<from>_<to>.xml` | the full bulletin cut into 5-year calendar periods | 0.4–353 MB | 0.05–6.0 GB |

- **Want a catalog?** `FINAL_catalog.xml` — origins, magnitudes, quality, uncertainties and the `pyr:` usability fields, minus the phases. This is the FDSN convention (`includearrivals=false`), and it is what most analyses need.
- **Want phases for a period?** the matching `FINAL_<from>_<to>.xml`. Which file holds an event follows from its date alone. The parts partition `FINAL.xml` exactly — no event appears twice, none is missing — and each is independently schema-valid, so `read_events` accepts a glob to recombine any subset.
- **Want everything at once?** `FINAL.xml`, on a machine with the memory for it.

Parts are far from equal, and five-year bins do not make them so: pick density rises from ~8 picks/event in the 1980s to ~28 in the 2020s, and the network densified on top of that. `FINAL_2020_2024.xml` alone holds **14 535 events and 414 393 picks — 41 % of every pick in the catalog** — and measured 6.0 GB to load, against 0.4 MB and 0.05 GB for `FINAL_1975_1979.xml`. So the split removes the 15 GB requirement but leaves one genuinely heavy file. If a harder ceiling is ever needed, `_SPLIT_YEARS` in `NLL_run/export_quakeml.py` is the single knob: setting it to 2 or 1 re-cuts every period, not only the dense ones. Delete the old `FINAL_<from>_<to>.xml` files first: the export does not, and a glob would then read events twice. `NLL_run/export_quakeml.py` takes `--no-catalog` / `--no-parts` to skip either companion, and `NLL_run/crop_quakeml.py` extracts a lat/lon box from an existing `FINAL.xml`.

```python
from obspy import read_events
cat = read_events('RESULT/FINAL_catalog.xml')   # ~2.6 GB, ~40 s
cat[0].extra['usable'].value                    # 'true' / 'false'

phases = read_events('RESULT/FINAL_2020_2024.xml')
phases[0].picks[0].extra['alternateStations'].value
```

For anything that does not need objects in memory, **stream instead**: `lxml.etree.iterparse` walks all 47 126 events of the full file at flat memory, and the `pyr:` fields are plain child elements of `<event>` and `<pick>` (namespace `{http://shallow-depth-dl-catalog/quakeml/1.0}`). That is how every verification of this file was run.

Three caveats a reader of `FINAL.xml` needs:

- **The hypocentre is the PDF expectation, and the mode is right beside it.** The preferred origin is the mean of the location PDF; the second origin is its maximum-likelihood point, and for a non-Gaussian event the two can sit further apart than the quoted error. That is not an inconsistency in the file — it is the honest shape of the answer, and `Ψ`, `C68` and `eta` say which events it applies to. A reader who wants one number should take the preferred origin, which is the one the uncertainty and the quality actually describe. The reasoning, and what changed when the catalog switched, is in [Which hypocentre the catalog reports](#which-hypocentre-the-catalog-reports).
- **The DOF scaling is mixed inside `OriginUncertainty`, by design.** The `ConfidenceEllipsoid` axes keep NLLoc's 3-DOF 68 % scaling, while `horizontalUncertainty` and the depth uncertainty carry the catalog's own `true_erh` (2-DOF) and `true_erz` (1-DOF). Those are the values the rest of the catalog uses, but neither is a projection of the other. NLLoc reports azimuth/dip for axes 1 and 2 only, so the major-axis orientation QuakeML requires is reconstructed from their cross product.
- **`Mag 0.00` on OMP events (5 210) is a placeholder, not a measurement**, and is written through unchanged because magnitudes are recomputed later. The raw OMP `.mag` files hold the literal string `0.0` for ~19 % of events; the neighbouring `0.1` bin holds 148, and the zero fraction falls from ~40 % to 0.3 % in 2013 when OMP began computing ML systematically. `LDG.py` and `RESIF.py` skip magnitude-less events instead of filling them, so a 0.00 from another source is real (one LDG event). Do not fit that bin as data.

---

## Complementary Analysis

Two driver scripts run the `complem_figures/` modules:
- `generate_complem_figures.py` — matplotlib figures: depth histograms, Gutenberg-Richter distributions, and per-period depth and error maps
- `generate_complem_maps.py` — PyGMT event maps for each of the 6 NLL zones and the merged NLL catalog (`pygmt_env`)

Both stop at the NLL stage; for the final SSST catalog, run the modules on `RESULT/SSST_result.csv`.

Each module can also be run standalone. The report figures (those with `--width-cm`) are drawn at their printed size (default 16 cm = `\linewidth` of an A4 page with 2.5 cm margins) and written as both a 300 dpi PNG and a vector PDF, so the report includes them at scale 1. Modules reading a `RESULT/*.csv` place events at the **PDF expectation** by default. `event_maps.py`, `profile_location_map.py`, `cross_section_panels.py`, `depth_histogram.py`, `pick_cross_section.py` and `seismicity_3d.py` accept `--solution maxlike` for the maximum-likelihood point (`maxlike_*` columns, or `latitude`/`longitude`/`depth` in a CSV written before `SAVE_NLLOC_EXPECTATION`). `cross_section.py` and `depth_maps.py` read `latitude`/`longitude`/`depth`, which equal the expectation in current CSVs.

| Script | Description |
|--------|-------------|
| `event_maps.py` | PyGMT map of seismicity coloured by depth (from `.obs` or a result `.csv`), with optional zone boxes, stations and cross-section overlays (`--profile`, `--profiles-default`) |
| `profile_location_map.py` | Location map of the cross-section profiles, labelled X–X′, with towns and a whole-range inset |
| `aoi_map.py` | The AOI boundary lines of `global_obs/filter_events_by_aoi.py` over the filtered RESIF and IGN+ICGC epicentres (read-only) |
| `source_depth_maps.py` | Two source bulletins side by side (IGN / LDG by default), coloured by depth, sized by magnitude |
| `ign_ldg_full_comparison.py` | Report Fig. 1.3: the two depth maps of `source_depth_maps.py` plus depth histograms of both bulletins and the depth difference / epicentral distance of the events both report (paired with the fusion's strict test, 2 s / 15 km) |
| `depth_maps.py` | Per-period windowed-median depth maps |
| `d90_maps.py` | D90 maps (depth above which 90 % of the events lie), at the expectation and at maximum likelihood, for all events and for `pyr:usable` ones |
| `displacement_map.py` | How far and which way hypocentres moved between two relocations (default NLL → SSST) |
| `error_maps.py` | Windowed-median ERH/ERV maps, one page per `--time-range`-year period or a single `--start`/`--end` page |
| `error_vs_quality.py` | Published ERH/ERZ against RMS, azimuthal gap, phase count and nearest-station distance |
| `depth_histogram.py` | Histogram of event depths |
| `depth_histogram_compare.py` | Depths of the same events before relocation, at the expectation and at maximum likelihood, three stacked panels |
| `gutenberg_richter.py` | Magnitude-frequency distribution (Gutenberg-Richter law) |
| `magnitude_regression.py` | The three magnitude-conversion regressions of `global_obs/generate_magnitude_models.py` as one figure |
| `cross_section.py` | Map + vertical cross-section of seismicity along one profile |
| `cross_section_panels.py` | Several depth sections of one profile side by side (default: Aneto before relocation / NLL / NLL-SSST) |
| `pick_cross_section.py` | Interactive picker: click a section's two ends on the seismicity map and see its depth section live (needs a display) |
| `station_map.py` | Map of seismic stations |
| `zone_map.py` | Overview map of the 6 NLL relocation zones, rebuilt from `run/nll_loc/GLOBAL_<N>/last.in` — so it needs stage 4 to have run, and raises otherwise |
| `network_history.py` | Seismicity per year, stations per year and temporary deployments on one time axis |
| `temporary_network_impact.py` | What the external picks of `add_temp_picks.py` added: phase-count timeline before/after, and distance to the nearest station |
| `event_ranking.py` | Ranks events by pdfVolume/ellipsoidVolume change (NLL → SSST); flags multi-zone and zone-changed events; carries the PDF-quality columns (Ψ, η) when present; optional whole-region gridmap PDF |
| `plot_pdf_cloud.py` | Interactive 3D Plotly visualization of one event's NLLoc PDF scatter-cloud across SSST iterations |
| `plot_pdf_cloud_2d.py` | Static 2-D view of the same cloud for one iteration: map view and vertical section, with the projected confidence ellipsoid |
| `ssst_evolution.py` | Per-zone plot of pdfVolume/EllipsoidLen3/RMS evolution across SSST iterations (convergence QC) |
| `seismicity_3d.py` | Interactive 3-D HTML map of the seismicity before relocation, after NLL and after SSST: click an event for its metadata and its trajectory across the three stages; year, magnitude and usable filters; vertical-exaggeration slider |
| `ssst_corrections.py` | Reconstructs and maps the SSST travel-time corrections themselves — a per-station/phase atlas (or a single page), the across-station spread, and the displacement SSST actually produced (see [below](#mapping-the-ssst-corrections--complem_figuresssst_correctionspy)) |
| `station_colocation.py` | Diagnostic for the 20 m co-location radius of [§1](#1-station-inventory-fusion): the observed distribution of station separations against what the merge actually merged |
| `workflow_diagram.py` | Workflow figure of the seven processing stages, their data products and side inputs |
| `basemap_lines.py` | Borders, shorelines and shaded relief shared by the maps. `--dump` (in `pygmt_env`) writes the caches the matplotlib maps read; they are not in git, and without them those maps have no relief or borders |

`event_ranking.py`, `plot_pdf_cloud.py`, and `ssst_evolution.py` are standalone diagnostics for the SSST stage, run directly rather than wired into `generate_complem_figures.py` / `generate_complem_maps.py`; they read `RESULT/NLL_result.csv`, `RESULT/SSST_result.csv`, and the per-zone `run/nll_loc/` / `run/ssst_loc/<run-name>/` outputs directly. `event_ranking.py` picks up the PDF-quality columns (`n_scat`, C68, `C68_sigma_n`, Ψ, η) automatically once `NLL_run/pdf_metrics.py` has annotated `SSST_result.csv`, and runs without them otherwise — they are post-SSST only, since `run/nll_loc/` holds no `.scat` clouds to compare against. It also shares that module's windowed-grid helper (`windowed_stat_grid`), so its gridmaps and the PDF-metric maps bin space identically.

`station_colocation.py` is the one diagnostic that looks at stage 1 rather than at the relocation. It reads the pre-merge stations from `stations/*/*.xml` (2 414 in the October 2026 run, to which the figures below refer) and the groups recorded in `GLOBAL_inventory.xml`, and asks whether 20 m is the right radius. The separations are bimodal with a real trough between 20 m and 200 m, so the threshold does sit in a gap — but it is not a free choice: 651 pairs fall within 20 m, 811 within 30 m, and the extra ones are almost all inside the dense nodal array `XI` (144 of 160), where genuinely distinct nodes would start collapsing into one code. Crucially it reads "merged" from the **outcome** rather than from the distance, which is what exposes the 423 pairs that merged from *beyond* the radius through the single-linkage chaining of `_combine_close_stations` and the 38 inside it that did not: 21 because `check_inventory` removed one of them by hand, 17 because the two stations ended in different groups.

```bash
python complem_figures/station_colocation.py             # → complem_figures/station_colocation/
python complem_figures/station_colocation.py --threshold 30
```

One folder here has no script of its own: `complem_figures/pdf_metrics/` receives the figures written by `NLL_run/pdf_metrics.py` (see [above](#location-pdf-quality-metrics--nll_runpdf_metricspy)).

### Mapping the SSST corrections — `complem_figures/ssst_corrections.py`

Standalone diagnostic that answers "what did SSST actually correct, and where". `Loc2ssst` writes an explicit correction grid per station and phase (`ssst_corr<i>/*.ssst.*`), but `run_SSST.py` deletes those directories to reclaim disk (the last set too, unless `--keep-grid`), so nothing of the correction field survives a finished campaign. The module recomputes it from the per-event `.hyp` locations, which do survive, using the formula `Loc2ssst` itself uses (`Loc2ssst.c:1091-1102` in the official source, `../NonLinLoc/src`):

```
corr_i(sta, pha, x,y,z) = SUM_e res_e * w_e / SUM_e w_e
w_e                     = exp(-|x_e - x|² / L_i²) + weight_floor
```

The distance is **event-to-grid-node** — the station's own position never enters the weight, which is what makes the correction *source*-specific. `res = obs − pred` and the correction is **added** to the predicted travel time, so **red = arrivals later than the 1-D model predicts** (the real path is slower), blue = earlier. Each iteration's field is an **increment** on the previous grids; the correction the final grids carry is the sum of the four.

The script follows the current schedule of `run_SSST.py` (four iterations). The October 2026 run had a fifth one at 1 km: on that run the script reads `loc_ssst_corr4`, the relocation made before the 1 km correction, not its published locations. The event counts, ρ and displacement values quoted below are those of the final run (`ssst_run2`). The spread map prints the ρ of the run it draws.

Two products, from one reconstruction:

- `<run>_station_atlas.pdf` — one page per station×phase field (all 327 with ≥ 100 usable arrivals, `--min-picks`): the four increments (`9999 → 50 → 15 → 5 km`, panels a–d) then their cumulative total (e), as depth-slice maps on a shared diverging scale, 3 rows × 2 at printed width with a one-line station header. `--product page --station STA:PHASE` writes a single such page, without header, as `<run>_<STA>_<PHASE>.png/.pdf`. Nodes with no event inside the smoothing kernel are greyed — the field there is only the station static term. A station falling in two zones is drawn in the zone where it has the most arrivals, since the two zones ran separate `Loc2ssst` passes over different event sets and their fields are independent.
- `<run>_spread_map.pdf` — one catalog-wide map: at each event, the spread **across its recording stations** of the total correction applied to its P picks. A correction common to every station of an event is absorbed exactly by the origin time and cannot move the hypocentre, so the across-station dispersion, not the mean, is the part of the field that *can* relocate. It is **not** a map of where SSST actually did relocate — see the caveat below.

```bash
python complem_figures/ssst_corrections.py                   # all three, ~7 min
python complem_figures/ssst_corrections.py --product displacement   # the impact map, <1 s
python complem_figures/ssst_corrections.py --product atlas --min-picks 300
python complem_figures/ssst_corrections.py --extract-only    # fill the parse cache
# presentation-quality pages for two chosen fields (~55 s each)
python complem_figures/ssst_corrections.py --product atlas \
    --stations FR.0041:P,RD.0038:P --map-spacing 0.005
# one page on its own, for the report
python complem_figures/ssst_corrections.py --product page --station CA.0051:S
```

Parsing the ~276 k per-event `.hyp` files takes ~100 s and is cached as `.npz` per (zone, iteration) in `run/ssst_corrections_cache/` (33 MB), so only the first run pays for it. The cache is keyed on the run name: delete it after a new campaign that reuses the same `RUN_NAME`.

**How the maps are drawn.** Nothing is interpolated between map nodes: `pcolormesh` draws one flat cell per node, and every node is an independent evaluation of the formula above. The smoothness on the page *is* the Gaussian kernel — the field is intrinsically smooth at scale `L`. That makes the node spacing a real constraint: the `--map-spacing` default of 0.02° is ~2.2 km in latitude and ~1.6 km in longitude at 43°N, finer than the smallest kernel (`L = 5 km`). The full atlas keeps it (212 s for 300 pages on the five-iteration October run); drop to `--map-spacing 0.005` with `--stations` for smoother cells on the pages that need to be publication-grade, at ~55 s per page.

**A shared map frame is optional.** By default each page is framed on its own station's events and the station itself — tight, but not comparable from page to page. `--extent=lon0,lon1,lat0,lat1` (the `=` form is required when `lon0` is negative) puts every page on one frame, clipped to each zone's `LSGRID` as read from `run/ssst/run_<N>_SSST.in`. That clipping matters: zone 2's correction grid spans only lon −2.20 to 1.74 at 43°N, so a full-Pyrenees frame is largely territory where `Loc2ssst` computed nothing, and it is greyed rather than filled with the station's static term. On a `-2.25,3.5,41.75,43.75` frame the zone grids cover 41 to 69 % of the page.

**The slice depth is data-driven, not fixed.** `--depth` defaults to each station's own median event depth (~6.9 km for `FR.0041`) rather than a round number. This matters because the kernel is 3-D: a slice `dz` off the event mass damps every contribution by `exp(−dz²/L²)`. That is harmless at `L = 15 km` but noticeable at `L = 5 km`: a fixed 10 km slice sits about 3 km off the catalog median depth of 6.6–7.3 km. Pass `--depth` only to compare stations on a common plane, accepting that cost.

**Validated against the binary.** `Loc2ssst` was re-run for real on zone 6 (station `FR.0047`, P and S) at both ends of the October 2026 schedule and compared node by node over all 303 × 313 × 40 nodes: max |diff| = 0.0000 ms at `L = 9999 km` (exact to float32) and 0.0736 ms at `L = 1 km`, against correction amplitudes of ±0.36 s. `Loc2ssst` independently reported "652 location files read, 163 accepted", matching the module's `LSPHSTAT` selection exactly. The check is cheap because `ihave_time_input_grids = flag_out_grid * flag_nlloc_outfile` (`Loc2ssst.c:590`): omitting `LOCFILES` from the control file makes `Loc2ssst` write the correction grid and skip the travel-time grids, so no `Grid2Time` rebuild is needed.

- `<run>_displacement_map.pdf` — **the impact map**: where SSST actually moved events, and which way. Each event's iteration-0 hypocentre against its final one — same picks, same parameters, only the corrected grids differing — so the difference is the corrections and nothing else, matched by `publicId`. Top panel: median distance moved, with arrows for the median horizontal displacement per 0.25° cell. Bottom panel: median change in depth, signed (red = pushed deeper). Over 54 688 events the median move is **1.05 km**, p90 **3.35 km** — but it is about 1 km or less through the dense central network and **2.5–3.5 km at the western and north-eastern margins**, which is the headline: SSST moves poorly-constrained edge events most.

**The spread map is not an impact map.** Measured against the *pure* SSST displacement — each event's iteration-0 location versus its final location, same picks, only the grids differing — over 41 498 events:

| | |
|---|---|
| `ρ(spread, displacement)` | **+0.16** |
| `ρ(spread, displacement \| Nphs)` | **+0.28** |
| median displacement, bottom → top spread quintile | 0.78 km → 1.15 km |

Disagreement between stations is *necessary* for an event to move but nowhere near sufficient: what displaces a hypocentre is the **azimuthal pattern** of the differential correction, and a standard deviation discards all of that geometry — spread distributed evenly around the azimuths largely cancels. The marginal ρ understates even this, because `Nphs` suppresses it (well-recorded events carry more spread, ρ = +0.47, yet resist moving, ρ = −0.17), the same confound documented for RMS against ERH in `pdf_metrics.py`. Use `--product displacement` for impact. (Those ρ figures are computed over the 41 498 events carrying a spread — ≥ 5 P picks — whose median displacement is 0.92 km; the displacement map itself uses all 54 688 matched events, median 1.05 km.)

Both catalog-wide maps share `windowed_median_map`, so they bin space identically. It is a **median** over a circular window — longitude scaled by `cos(lat)` so the window is round in km — because displacement is heavy-tailed (one event moves 61.5 km) and a mean would let single events paint whole neighbourhoods.

Two further properties worth knowing before reading the figures: the increments are **not** monotonically decreasing — they peak at `L = 15 km` (August 2026, not measured again), the scale at which the residual field carries genuine spatial structure — and the events feeding the corrections are a strict subset of the catalog, since `LSPHSTAT` (RMS ≤ 0.15 s, Nphs ≥ 6, gap ≤ 200°, Len3 ≤ 10 km) admits 25 969 events at iteration 0, rising to 35 991 by the final relocation as the locations improve.

`event_maps.py` and `zone_map.py --bulletin` apply a quality filter (erh ≤ 3 km, erv ≤ 3 km, gap ≤ 300°, rms ≤ 0.5 s) by default; use `--no-filter` for pre-relocation catalogs where errors are unavailable. `profile_location_map.py` applies it only with `--filter`; the other maps have none.

`zone_Arette/` contains a focused analysis of the Arette seismic zone, including gap/RMS statistics across different station distance cutoffs and yearly temporal analysis.

---

## Dependencies

| Package | Use |
|---------|-----|
| `obspy` | Seismic data I/O, FDSN client, inventory management |
| `pandas`, `numpy` | Data manipulation |
| `pyarrow` | Parquet I/O (`temp_picks/convert_picks.py`'s `TEMP_STB` format) |
| `scipy` | ODR regression, spatial queries (KDTree), statistics |
| `scikit-learn` | Regression diagnostics (R²) for magnitude models |
| `matplotlib`, `seaborn` | Plotting |
| `plotly` | Interactive 3D PDF-cloud visualization — `complem_figures/plot_pdf_cloud.py` |
| `xarray` | Imported by `cross_section.py` and `zone_Arette/plot_cross_section.py`; also PyGMT's grid type |
| `pygmt` | Geographic maps |
| `joblib` | Magnitude model serialization |
| `requests` | ICGC catalog fetching |
| `lxml` | Streaming XML: `temp_picks/convert_picks.py`, `NLL_run/crop_quakeml.py` |
| `seisbench`, `torch`, `gamma` | `run_gamma_detection.py` only |
| `pyproj` | Coordinate transformations |
| **NonLinLoc** | Probabilistic earthquake location — Vel2Grid, Grid2Time, NLLoc, Loc2ssst (external tool, currently a locally patched build, see [§4](#4-earthquake-relocation-nonlinloc); invoked automatically by `run_NLL.py` / `run_SSST.py`) |
| **Pyrocko** / **cake** | Theoretical travel-time computation (`temp_picks/build_theoretical_tables.py`) |

---

## A note on AI assistance

Parts of this codebase were written or modified with the help of **[Claude Code](https://claude.ai/code)** (Anthropic). As a researcher, I believe in being transparent about the use of AI tools in scientific work. All AI-generated code in this project has been reviewed before being committed to the main branch.

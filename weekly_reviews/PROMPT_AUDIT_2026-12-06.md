# Instruction-File Audit — 2026-12-06

Audited at `claude` @ 00b817a. The previous audit is `PROMPT_AUDIT_2026-11-01.md`, at 77df86a.

Since that audit, the instruction files have changed in four ways. `CLAUDE.md` gained the `conda run` warning and `station_map.py` in the `pygmt_env` list. `complem_figures.md` grew by about 7 300 characters: relief background, `d90_maps`, `pick_cross_section`, `workflow_diagram`, `--faults`, `--mag_version` and others. `ssst.md` and `ssst_corrections.md` each gained a relief note.

**None of the 16 findings of 2026-11-01 has been addressed.** None of the pipeline modules they cite (`fetch_inventory/`, `fetch_obs/`, `NLL_run/generate_regional_runfiles.py`, `run_NLL.py`, `run_SSST.py`) has changed since. I re-checked each one against the current tree, and they are carried forward below with updated line numbers. One is narrowed: `error_maps.py` now reads `expect_lat`.

## Files audited
- CLAUDE.md (82 lines / 8 235 characters)
- .claude/rules/complem_figures.md (50 / 17 270)
- .claude/rules/export.md (31 / 5 280)
- .claude/rules/fetch_harmonize.md (37 / 3 683)
- .claude/rules/inventory.md (21 / 4 119)
- .claude/rules/nll.md (52 / 6 909)
- .claude/rules/python_patterns.md (189 / 5 370)
- .claude/rules/results_format.md (28 / 4 131)
- .claude/rules/ssst.md (39 / 6 673)
- .claude/rules/ssst_corrections.md (31 / 6 225)
- .claude/rules/temp_picks.md (30 / 5 930)

No other CLAUDE.md / CLAUDE.local.md / AGENTS.md is tracked, and nothing else under `.claude/` is tracked. Every rules file is under 40 000 characters, and the root file is under 200 lines.

These checks came back clean:
- All identifiers introduced since last month exist, with the stated meaning: `NO_INFO_FILL`, `label_profile_ends`, `compass_point` (in `event_maps.py`, with PyGMT imported only inside the function at `:358`), `EventMapsParams.inset_corners`, `--profile-inset` / `--profile-name` (event_maps CLI), `--map-bulletin`, `REPORT_REGION`, `ABOVE_SEA_COLOR`, `draw_relief_pygmt`, `_relief_grey`, `_EVENT_COLOR`, `error_maps --split`, `network_history --mag_version`, `zone_map --background`, `workflow_diagram --horizontal` / `--width-cm` / `plot_workflow_horizontal`, `d90_maps --step/--radius/--min-n`, `_dest_point`, `event_maps --faults`, `--no-dem` in `ssst_corrections.py` and `pdf_metrics.py`. The `faults/` paths are gitignored, and the conversion commands quoted in the rules match the docstring at `event_maps.py:19-22`.
- `d90_maps.py` and `pick_cross_section.py` are documented as `seisbench_env`, and neither imports PyGMT or xarray.
- The anchors `fetch_all_bulletins.py:46-49` and `fuse_bulletins.py:979` still point at the described code.
- Three `.py` files were added in the last 35 days: `complem_figures/d90_maps.py`, `complem_figures/pick_cross_section.py` and `complem_figures/workflow_diagram.py`. All three are documented in `complem_figures.md`.
- No instruction file hard-codes a Claude model ID.

## Findings

### CLAUDE.md
- **[High]** Line 48 (carried over, unfixed): "Stage 1's elevation fill is the only step that reaches the network (~3 min); `--no-fill-elevations` skips it." This is wrong in three ways:
  1. `merge_inventory` calls `_combine_close_stations` unconditionally (`fetch_inventory/merge_station_inventories.py:538`), and through `_arbitrate_group_elevation` that function queries OpenTopoData whatever `fill_elevations` says. Only `_fill_station_elevations` is gated, at `:540-543`.
  2. Stage 2 downloads too: an FDSN `Client` in `fetch_obs/RESIF.py`, and `requests.get` on sismocat in `fetch_obs/ICGC.py`.
  3. `--no-fill-elevations` exists only on the `merge_station_inventories.py` CLI (`:582`). `build_global_inventory.py` takes no flags.

  Proposed edit:
  - old: `` - ⚠ Stage 1's elevation fill is the only step that reaches the network (~3 min); `--no-fill-elevations` skips it. ``
  - new: `` - ⚠ Network access: stage 2 downloads RESIF (FDSN) and ICGC (sismocat web) bulletins, and stage 1 queries OpenTopoData (EU-DEM) twice — for the elevation fill (~3 min, skipped by `MergeInventoryParams.fill_elevations=False` / `merge_station_inventories.py --no-fill-elevations`; `build_global_inventory.py` takes no flags) and for the per-group elevation arbitration (`_arbitrate_group_elevation`), which no flag disables. ``
- **[Medium]** Line 37 (carried over, narrowed): "Every `complem_figures` reader defaults to the expectation; `--solution maxlike` switches." This contradicts `.claude/rules/complem_figures.md:11`, which names `cross_section.py` as the exception. The code agrees with the rules file: `cross_section.py:308` reads `df['latitude']`, and `depth_maps.py:66` returns `latitude/longitude/depth`. `error_maps.py` now reads `expect_lat` (`:127`), so it is no longer an exception.

  Proposed edit:
  - old: ``Every `complem_figures` reader defaults to the expectation; `--solution maxlike` switches.``
  - new: ``Every `complem_figures` reader defaults to the expectation (`--solution maxlike` switches where offered), except `cross_section.py` and `depth_maps.py`, which read `latitude`/`longitude`/`depth` — the expectation only on a CSV written in expectation mode.``
- **[Medium]** Line 38 (carried over): "**0.05 s P / 0.15 s S** everywhere (fetch, …)". This contradicts `.claude/rules/fetch_harmonize.md:21`, which describes the OMP exception. The code confirms the exception: `fetch_obs/OMP.py:239,275` write `0.05` or `0.10` for P and for S.

  Proposed edit:
  - old: ``**0.05 s P / 0.15 s S** everywhere (fetch, `LOCQUAL2ERR`, added picks).``
  - new: ``**0.05 s P / 0.15 s S** (fetch, `LOCQUAL2ERR`, added picks) — except OMP picks at fetch, 0.05 s / 0.10 s when flagged, for P and S alike.``
- **[Low]** Line 56: the `pygmt_env` list omits three scripts that import PyGMT at top level:
  - `complem_figures/zone_map.py:56` (`import pygmt as pg`)
  - `zone_Arette/plot_arette_nll_map.py:13`
  - `zone_Arette/plot_cross_section.py:1,7` (pygmt and xarray)

  The general rule on line 54 ("for the modules importing PyGMT or `xarray`") does cover them, so this only matters if the list is read as exhaustive.

  Proposed edit: append `` `zone_map.py`, `zone_Arette/plot_arette_nll_map.py`, `zone_Arette/plot_cross_section.py`, `` after `` `station_map.py`, ``.

### .claude/rules/complem_figures.md
- **[Medium]** Lines 13, 18 and 24 against line 37 (new this month): the size of `SSST_result.csv` contradicts itself.
  - Lines 13, 18 and 24, added 2026-11-02 to 11-13, say "3 690 of **46 938** in `SSST_result.csv`", "25 185 of 46 938" and "`pyr:usable` drops only 789 of 46 938".
  - Line 37 (`seismicity_3d.py`) gives the SSST stage **46 224** events and "45 356 usable on today's CSV".
  - Elsewhere the count is also 46 224: CLAUDE.md:29, `ssst.md:20` ("50 918 → 46 224"), and `export.md:15,25`, with `export.md:22` giving 45 415 usable / 809 unusable.

  46 938 − 789 = 46 149 usable, which matches neither 45 356 nor 45 415. These look like two different SSST runs, probably following the 2026-10-23 NLL run (51 568 events) cited in `nll.md:52`. Only line 52 is labelled with its run. Which count matches the current `RESULT/SSST_result.csv` is UNVERIFIABLE here, because `RESULT/` is gitignored.

  Proposed edit: label every count with its run. For example:
  - old (line 37): `(57 856 / 50 918 / 46 224)`
  - new: `(57 856 / 50 918 / 46 224 on the pre-2026-10-23 run; the relief, network_history and d90 figures above were made on the later run, 46 938 SSST events)`

  Then update CLAUDE.md:29 and `ssst.md:20` to whichever run is current.
- **[Low]** Lines 46 and 48 (carried over): these cross-references dangle.
  - Line 46: "`NLL_run/pdf_metrics.py` (see above)". That description lives in `ssst.md:25-39`.
  - Line 48: "the two driver scripts above". `generate_complem_figures.py` / `generate_complem_maps.py` appear only in the frontmatter.

### .claude/rules/inventory.md
- **[High]** Line 19 (carried over, unfixed): "⚠ **This is the only step of the pipeline that reaches the network** …; `--no-fill-elevations` / `MergeInventoryParams.fill_elevations=False` skips it". The evidence is the same as for CLAUDE.md:48. Line 18 of this same file introduces the EU-DEM arbitration, which reaches the network unconditionally.

  Proposed edit:
  - old: ``⚠ **This is the only step of the pipeline that reaches the network** (~1 s/station, so ~3 min); `--no-fill-elevations` / `MergeInventoryParams.fill_elevations=False` skips it``
  - new: ``⚠ **Reaches the network** (~1 s/station, so ~3 min); `--no-fill-elevations` (`merge_station_inventories.py` CLI only — `build_global_inventory.py` takes no flags) / `MergeInventoryParams.fill_elevations=False` skips this fill but **not** `_arbitrate_group_elevation`, which still queries EU-DEM for every group spreading over `ELEVATION_TOLERANCE`. Stage 2 (RESIF FDSN, ICGC web) also downloads``
- **[Medium]** Line 5: the glob `stations/**` matches no tracked file, because `stations/` is gitignored. It probably fires as intended on local data. Proposed edit: none, if matching untracked local files is intended.

### .claude/rules/nll.md
- **[Medium]** Line 19 (carried over): the anchor `NLL_run/generate_regional_runfiles.py:303-353` has drifted. The control file is now built at lines 326-381: `lines = []` at 326, `LOCQUAL2ERR` at 377, `LOCPHSTAT` at 378, and the write at 380-381.

  Proposed edit:
  - old: `` `NLL_run/generate_regional_runfiles.py:303-353` ``
  - new: `` `NLL_run/generate_regional_runfiles.py:326-381` (`generate_run`) ``
- **[Medium]** Line 38 (carried over): the anchor `run_NLL.py:62-69` has drifted. `_ZONES = {` is now at line 65, the boxes at 66-71, and the closing brace at 72.

  Proposed edit:
  - old: `` `run_NLL.py:62-69` ``
  - new: `` `run_NLL.py:65-72` (`_ZONES`) ``
- **[Medium]** Lines 51-52 (carried over): the two lines contradict each other.
  - Line 51 says `obs/NLL_result.obs` has "50 918 events / 711 721 picks".
  - Line 52 says "(same events, 1 059 360 picks on the 2026-10-23 run, 51 568 events from 727 742 picks …)".

  The finding on complem_figures.md above shows the run mix-up has spread.

  Proposed edit:
  - old: `(same events, **1 059 360 picks** on the 2026-10-23 run, 51 568 events from 727 742 picks: +331 618, +45.6 %; SANIMS alone +13 466)`
  - new: `(same events as its input. 2026-10-23 run: 51 568 events / 727 742 → **1 059 360 picks**, +331 618, +45.6 %, SANIMS alone +13 466. The 50 918-event figures above and in ssst.md / complem_figures.md are from the earlier NLL run)`
- **[Medium]** Line 5: the glob `run/nll/**` matches no tracked file (`run/` is gitignored). Proposed edit: none, if intentional.
- **[Low]** Line 24 (carried over): "`VGGRID` / `LOCGRID` … `nz = 761`". Only `LOCGRID` uses 761 nodes. `VGGRID` defaults to `[9000, 800]`, which gives 800 depth nodes.

### .claude/rules/results_format.md
- **[Medium]** Line 3: the glob `RESULT/**` matches no tracked file (`RESULT/` is gitignored). Proposed edit: none, if intentional.

### .claude/rules/ssst.md
- **[Medium]** Line 9: the glob `run/ssst/**` matches no tracked file (`run/` is gitignored). Proposed edit: none, if intentional.
- **[Low]** Lines 17 and 19 (carried over):
  - The CLI list omits `--rebuild-grids` (`run_SSST.py:312`).
  - "`--decaff` (allow sleep, §4)" points to a section that now lives in CLAUDE.md ("Sleep").
  - Line 17 calls SSST the "Final stage", although stage 7 (export) follows it.

### .claude/rules/ssst_corrections.md
- **[Low]** Line 10 against line 20 (carried over): the "pure SSST displacement" is median 1.09 km / p90 4.74 km on line 10, but 1.33 km / 6.85 km on line 20. They may cover different event subsets. This is UNVERIFIABLE without the run outputs.

### Coverage
- **[Low]** `run_gamma_detection.py` (top level) is still matched by no stage rules file and mentioned by no instruction file. It is a standalone PhaseNet + GaMMA script outside the 7-stage pipeline.

## Summary
11 files audited, 18 findings (2 high, 10 medium, 6 low).

New this month:
- the `SSST_result.csv` size contradiction (46 938 against 46 224) inside `complem_figures.md` and across files;
- the incomplete `pygmt_env` list.

The other 16 findings are carried over from 2026-11-01. The two High findings are the network-access hazard, still unfixed: elevation arbitration queries OpenTopoData even with `--no-fill-elevations`, stage 2 downloads RESIF and ICGC, and `build_global_inventory.py` accepts no flags.

Note: skills, agents and settings in ~/.claude/ are local to the user's machine and not covered here; run `/doctor prompt-audit` locally for those.

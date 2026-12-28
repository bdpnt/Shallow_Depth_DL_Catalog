# Audit decisions

What was decided for each audit finding. This file replaces the audit reports up to
2026-12-27 (weekly audits, instruction-file audits of 2026-11-01 and 2026-12-06, and
the consolidated review of 2026-10-01). Their full text is in git history:
`git show cb74858:weekly_reviews/<file>`.

- **Accepted**: the change was made (commit given).
- **Rejected**: decided not to change, with the reason. Do not report it again.
- **Open**: known, no decision taken. None blocks the rerun.

When a new audit is handled, add its findings here and delete its report.

## Accepted

| Date | File | Change | Commit |
|---|---|---|---|
| 2026-12-28 | `fetch_obs/OMP.py` | Hour corrected on the 103 lines where TPOBS shows exactly one hour is missing | `49e1bb6` |
| 2026-12-28 | `export_quakeml.py`, `cross_section.py` | An event is usable only if `n_scat`, Ψ **and** η are present | `c421893` |
| 2026-12-28 | `pick_cross_section.py` | Printed command includes the error limits and the solution | `b2fd16b` |
| 2026-12-28 | `ign_ldg_full_comparison.py` | Pairing described as it is done (2 s / 15 km, no magnitude limit) | `6913717` |
| 2026-12-28 | `error_maps.py` | Colour bar of the split vertical-error page labelled ERZ | `2b068f3` |
| 2026-12-28 | `displacement_map.py` | Docstring: neighbouring arrows share some events | `f342f39` |
| 2026-12-28 | `nll.md` | Zone boxes cited by name, not by line | `1b5e7cb` |
| 2026-12-28 | `merge_station_inventories.py` | Operator's answers logged; spaces in them ignored | `6f18040`, `28402c1` |
| 2026-12-28 | six entry points | `--help` added; it used to start the script | `6d30d8f` |
| 2026-12-28 | `ssst_corrections.py` | Events without coordinates skipped; spread map prints its own ρ | `93e887c` |
| 2026-12-28 | README, `CLAUDE.md`, rules | Checked against the code and corrected, including the findings of the two instruction-file audits (network access, OMP pick errors, `--solution`, `pygmt_env` list, mixed event counts, `VGGRID`, `--rebuild-grids`) | `cb74858` |
| 2026-12-22 | `merge_station_inventories.py` | `--no-fill-elevations` still used the network, and the elevation arbitration: replaced by one EU-DEM check with `--no-dem` | `5f20b86` |
| 2026-12-22 | `cross_section_panels.py` | Fault files left open: the code that read them was removed | `a88d753` |
| 2026-12-22 | `d90_maps.py` | Column check rewritten for the Ψ/η rule | `7b4e9c2` |
| 2026-12-22 | `fetch_obs/OMP.py` | S kept when P quality is 4 (reverses the 2026-10-14 decision to skip) | `e18da48` |
| 2026-10-14 | `fetch_obs/OMP.py` | Negative pick seconds rolled back from the pick's own minute | `3519e7a` |
| 2026-10-14 | `fetch_obs/LDG.py` | 93 picks dated one day late moved back | `6f0fac3` |
| 2026-10-14 | `build_global_bulletin.py`, `fuse_bulletins.py` | Explicit list of the six source bulletins | `84fdce5` |
| 2026-10-14 | `reformate_obs.py` | Old `.nlloc_obs` files deleted before writing | `678a5b5` |
| 2026-10-14 | `export_quakeml.py` | Unpacking error in `_ambiguous_codes` | `8764da8` |
| 2026-10-14 | `convert_picks.py` | `TEMP_OTH`: quality-4 lines dropped whole, S read from the card's HH:MM, full HYPO71 cards | `4c78ca0`, `1f45273`, `7828db5` |
| 2026-10-14 | `match_picks.py` | "Within 20 km" count | `5548b53` |
| 2026-10-14 | `error_maps.py`, `ssst_corrections.py`, `depth_histogram.py`, `zone_map.py`, `plot_pdf_cloud_2d.py` | Empty period, map frame, empty selection, zone folder, help text | `e688c25`, `2921e4d`, `e39075f`, `4654c43`, `8ddb7fb` |

## Rejected

| Date | File | Finding | Reason |
|---|---|---|---|
| 2026-12-28 | `fetch_obs/OMP.py` | Filter out picks earlier than, or far from, their origin | No rule is 100 % sure (157 of 224 suspects were good picks); EDT tolerates a few outliers |
| 2026-12-28 | `ssst_corrections.py` | Schedule fixed to four iterations, wrong final pass on `ssst_run1` | Will not be used on `ssst_run1` again |
| 2026-12-28 | `workflow_diagram.py` | Decision markers misplaced at widths other than 17.4 cm | No other size needed for now |
| 2026-10-14 | `seismicity_3d.py` | Row-by-row `classify()` | 0.38 s; vectorizing would duplicate the `pyr:usable` rule |

No longer applies: `LOCSEARCH` not reaching SSST (the control files hold 5 000 points and
stage 4 rewrites them); open-file limit refused by macOS (this Mac allows 184 320 per
process); `dip_reject` on a missing `true_erz` (dip test removed). The rules-file globs on
git-ignored folders are intentional.

## Open

### To follow
- `run_zone.py`, `run_ssst.py`: `_NLL_BIN` is an absolute path to the local patched
  NonLinLoc. Used on purpose for the rerun; other machines cannot run it as is.

### Wrong only on inputs not seen so far
Items marked † date from the 2026-10-01 review and were not checked again since.

- `convert_picks.py`: a QuakeML pick without `phaseHint` or `waveformID`, or a phase other than P/S in SANIMS; a SISCAN weight made of spaces stops the conversion.
- `fetch_obs/OMP.py`: an unreadable pick time stops the conversion (none in the raw files); P = 9 lines counted as off-scale digits in the log.
- `merge_station_inventories.py`: blacklisted station without an elevation. `_fill_missing_elevations.py`: the hand-run `_get_elevation()` truncates, and returns 0 on failure.
- `crop_quakeml.py`: `--output` equal to `--input` destroys the input.
- `ssst_corrections.py`: a malformed `--extent` gives a traceback instead of a usage error.
- `pdf_metrics.py` imports `basemap_lines.py` at start, so `run_SSST.py` fails if that file is broken.
- `cross_section.py`: colour bar drawn when no event has the metric. `cross_section_panels.py`: needs the git-ignored fault files. `network_history.py --mag_version`: magnitude `None`, or no large event. `displacement_map.py`: no event in common; colour limits include events outside the map (no effect measured). `ign_ldg_full_comparison.py`: empty histogram, fixed "per 0.5 km" label, global GMT settings, temporary colour file, files read twice.
- `profile_location_map.py`: comment places the two colour-bar triangles the wrong way round. `build_global_bulletin.py`: comment on the ICGC/IGN order.
- † `fuse_bulletins.py`: unbounded loops without a final blank line; mean of no magnitude; command-line loose limits 30 km / 10 s instead of 50 / 30.
- † `merge_regional_results.py`: tie-breaking in the log, zero-length axis, missing or empty zone CSV.
- † `remap_picks_to_unified_codes.py`: a lone candidate accepted outside its dates. `filter_events_by_aoi.py`: in-place rewrite not atomic. `apply_magnitude_models.py`: misleading "model missing". `reformate_obs.py`: duplicate `publicId`. `generate_regional_runfiles.py`: unknown station, fixed 4-line header. `generate_ssst_runfiles.py`: fixed `nz_ls`. `run_SSST.py`: spaces in `--zones`. `fetch_obs/OMP.py`: `23:59:60`.
- † Fixed column counts assumed in `filter_distant_picks.py`, `match_picks.py`, `export_quakeml.py`, `ssst_corrections.py`.
- † Figures: `depth_maps.py` (`time_range` ignored in the period end), `ssst_evolution.py` (shared axis limits, logarithm of values ≤ 0), `plot_pdf_cloud.py`, `plot_pdf_cloud_2d.py`, `event_maps.py`, `event_ranking.py`, `temporary_network_impact.py`, `network_history.py` (empty or missing data, legend).

### Speed
- `run_ssst.py`: event files copied again at each iteration, chunk outputs copied then deleted. †
- `depth_maps.py`: slow double loop. `merge_regional_results.py`: row-by-row `true_erh`. `station_colocation.py`: same sort twice. †
- `error_maps.py`: relief drawn twice per page. `d90_maps.py`: row-by-row `classify()`. `convert_picks.py`: emptied events stay in memory.

### Unused code and old text
- Unused: `sys` in `fuse_bulletins.py` and `remap_picks_to_unified_codes.py`; `mean` import in `fuse_bulletins.py`; `_PROJECT_ROOT` in `merge_pyrenees_picks.py`, `reformate_obs.py`, `workflow_diagram.py`; `_GAUSS_ENTROPY_3D` in `pdf_metrics.py`; the `ref` model in `build_theoretical_tables.py` †.
- Old text: J and "~82 sample counts" in `pdf_metrics.py`; `_SPLIT_BUDGET_GB` in `export_quakeml.py`; `_build_skeleton_conf` docstring in `run_ssst.py` †; references to moved sections in `ssst.md` and `complem_figures.md`.
- Raw errors instead of clear messages: missing input in `convert_picks.py`, `merge_omp_picks.py`; missing NonLinLoc binaries in `run_zone.py`; `os.chdir` in the deprecated `parse_nll_output.py`. †

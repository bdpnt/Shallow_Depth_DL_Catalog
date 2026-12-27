# Weekly Code Audit — 2026-12-27

Scope: Python files changed on `claude` since 2026-12-20 (commits `4192e0b` … `ab706b5`, diffed against `b4d9a5b`).

## Files reviewed
- NLL_run/export_quakeml.py
- NLL_run/generate_regional_runfiles.py
- NLL_run/pdf_metrics.py
- NLL_run/quality_flags.py
- NLL_run/run_ssst.py
- complem_figures/cross_section.py
- complem_figures/cross_section_panels.py
- complem_figures/d90_maps.py
- complem_figures/error_vs_quality.py
- complem_figures/event_ranking.py
- complem_figures/plot_pdf_cloud.py
- complem_figures/plot_pdf_cloud_2d.py
- complem_figures/seismicity_3d.py
- complem_figures/ssst_corrections.py
- complem_figures/ssst_evolution.py
- fetch_inventory/_fill_missing_elevations.py
- fetch_inventory/merge_station_inventories.py
- fetch_obs/ICGC.py
- fetch_obs/IGN.py
- fetch_obs/OMP.py
- run_SSST.py
- add_temp_picks.py
- run_NLL.py
- NLL_run/filter_distant_picks.py
- temp_picks/convert_picks.py
- temp_picks/match_picks.py

## Findings

### NLL_run/export_quakeml.py
- **[Medium]** Lines 416–422 (`classify`): an event with `n_scat` present but `Psi` NaN is now exported as `pyr:usable="true"`. `pdf_metrics.event_metrics` produces exactly that case on a singular covariance (line 349–350: `n_scat` and `eta` set, `C68`/`C68_sigma_n`/`Psi` NaN) and when `C68_sigma_n == 0`. `NaN < PSI_FLAG` is False, so no reason is appended. Before this week such events were rejected, though only by accident: `bool(NaN)` on `dip_reject` was True. CLAUDE.md defines usable as "Ψ ≥ −2 **and** η < 0.10 **and** metrics present". Fix: also reject when `pd.isna(row['Psi'])` or `pd.isna(row['eta'])` (e.g. reason `no_pdf_metrics` or `degenerate_pdf`). Do the same in `complem_figures/cross_section.py:331` (`usable_mask`) and in any other figure that uses `n_scat.notna() & ~is_flagged(...)`, so `--usable` still matches the export.

### NLL_run/generate_regional_runfiles.py
- **[Medium]** Line 363: the `LOCSEARCH` change (500 → 5000 scatter points) only reaches the SSST stage if `run/nll/run_<N>_DELAYS.in` is regenerated. `generate_ssst_runfiles.py` copies `LOCSEARCH` unchanged from that file (its docstring, line 14). The `DELAYS.in` files are only written by `run_NLL.py`, which the hazards section warns rewrites `obs/GLOBAL.obs` and rebuilds every grid. So `ssst_run2` will quietly keep drawing 500 points unless the operator knows this. Fix: write `LOCSEARCH` in `generate_ssst_runfiles.py` (as is already done for `LOCHYPOUT`/`VGGRID`), or have it warn when the inherited value differs. After the run, `n_scat` in `RESULT/SSST_result.csv` (~5000 vs ~479) shows which one was used.

### NLL_run/run_ssst.py
- **[Low]** Lines 189–198 (`_raise_open_file_limit`): macOS reports the hard `RLIMIT_NOFILE` as `RLIM_INFINITY` but refuses `setrlimit` above `kern.maxfilesperproc`. When that is below 20480, the call raises, the limit stays at the shell's 256, and the run stops, although a value such as 10240 would have been accepted. Fix: on failure, retry with decreasing values (e.g. 10240, 4096) down to `_OPEN_FILES_MIN` before raising. The error message also suggests `ulimit -n 20480`, which fails the same way.

### NLL_run/pdf_metrics.py
- **[Low]** Line 104: `_GAUSS_ENTROPY_3D` is dead code now that J (negentropy) has been removed. The `whiten` docstring (line 220) still says "the reference Gaussian for both J and C68". Remove both.
- **[Low]** Lines 254–263 (`gaussian_null`): the docstring and the "~82 distinct sample counts" comment describe the 500-point clouds. With `LOCSEARCH` at 5000, each distinct n costs 500 whiten + eigh passes on 5000×3 arrays: still cheap, but the timing figures (~50 s for the metrics, in `ssst.md`) and the `n=479` example will be out of date. Update them after the first `ssst_run2` metrics pass.

### complem_figures/ssst_corrections.py
- **[Medium]** Lines 143–146: `_CHAR_DISTS` / `_N_ITER` are hardcoded to the new 4-iteration schedule, but `--run-name` still accepts `ssst_run1`, which `ssst.md` says to pass to the figure scripts to read the October run. On `ssst_run1`, `load_all` reads only `loc_ssst_corr0..4`, and the "final" location (lines 923 and 1004: `cache[(zone, len(_CHAR_DISTS))]`) becomes `loc_ssst_corr4`, which is not the final pass there (`corr5` is). The L = 1 km increment is silently dropped and the spread/displacement products use the wrong iteration. `station_page` would also index past `tags = 'abcde'` if five increments were passed. Fix: derive the schedule from the `loc_ssst_corr*` directories on disk (`pdf_metrics.find_iteration_dirs`), or fail clearly when the highest `loc_ssst_corr<i>` ≠ `len(_CHAR_DISTS)`.

### fetch_obs/OMP.py
- **[Low]** Lines 117–135 (`_arrival`, line 123): the docstring (and the module docstring) say an "unreadable arrival time drops that phase only". But `float(second_str)` raises `ValueError` on a malformed field that is non-empty and has no `*`, which aborts the whole conversion. Fix: wrap it in `try/except ValueError: return None`.
- **[Low]** Line 280: `n_unknown_digit` also counts every P of a relative line (`quality_p == '9'`), since `'9'` is not in `_P_ERR`. The "Arrivals with an off-scale digit" log line therefore mixes real off-scale digits with expected relative-timing lines. Fix: skip the count when `relative`.

### fetch_inventory/merge_station_inventories.py
- **[Low]** Line 307: the blacklist branch formats `{declared:g}`. If a blacklisted station is ever loaded with `elevation=None`, this raises `TypeError`, while the other branches handle `None`. Use `{declared}` as the `no EU-DEM value` branch does.

### temp_picks/convert_picks.py
- **[Low]** `convert_temp_sis`, `weight = int(row.weight or 0)`: the docstring says a blank SEISAN weight means 0, but only an empty string is handled. `findtext` returns the element text unchanged, so a whitespace-only `<nordic_pick_weight> </nordic_pick_weight>` raises `ValueError` and aborts the whole SISCAN conversion. Fix: `int((row.weight or '').strip() or 0)`.

### Other files
`quality_flags.py`, `run_SSST.py` (test mode / `_Paths`), `ICGC.py` / `IGN.py` (`_next_day` rollover), `_fill_missing_elevations.get_elevations`, and the `ssst_run2` / Ψ-η renames in `cross_section_panels.py`, `d90_maps.py`, `error_vs_quality.py`, `event_ranking.py`, `plot_pdf_cloud*.py`, `seismicity_3d.py`, `ssst_evolution.py`; plus `ab706b5` (`MAX_DISTANCE_KM` shared by `filter_distant_picks.py` / `run_NLL.py` / `match_picks.py`, the post-association 80 km cut, SISCAN ordering in `add_temp_picks.py`): no issues found. Unused imports flagged by pyflakes in `cross_section.py` (`xarray`, `gaussian_filter`, locals `R`, `gap`) predate this week and are not listed.

## Summary
26 files reviewed, 10 issues found (3 Medium, 7 Low).

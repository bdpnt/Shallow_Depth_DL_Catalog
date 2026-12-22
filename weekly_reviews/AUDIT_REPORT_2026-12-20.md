# Weekly Code Audit — 2026-12-20

## Files reviewed
Changes since the 2026-12-13 audit (`ab20778..3b74ebb`), all in `complem_figures/`:
- complem_figures/displacement_map.py (new, 58d75ff)
- complem_figures/cross_section_panels.py (552ba6e)
- complem_figures/network_history.py (d5c3d62)
- complem_figures/temporary_network_impact.py (4161060)
- complem_figures/error_maps.py (85a61d8)
- complem_figures/event_maps.py (a591056)
- complem_figures/aoi_map.py, station_map.py, zone_map.py, ign_ldg_full_comparison.py (50 km scale bar only)
- complem_figures/workflow_diagram.py (label text only)

## Findings

### complem_figures/displacement_map.py
- **[Medium]** Lines 10–12, 134–135: the docstring says the arrows use a 0.25° cell with a 0.125° window radius, "so no arrow is carried by a neighbouring cell's events". That is not true in longitude. `windowed_median_map` (`ssst_corrections.py:975-981`) multiplies longitude by cos(mean lat) before the radius query, so a radius of 0.125 reaches 0.125 / cos(42.7°) ≈ 0.17° east and west. The cell half-width is only 0.125°, so each arrow also takes in events from the cells to its east and west. Fix: pass `radius=0.125 * cos(mean lat)` to stay inside the cell, or change the docstring to say the window overlaps the neighbouring cells east and west.
- **[Low]** Lines 132–135, 144, 157: the grids cover every matched event, i.e. the full catalogue extent (about 41.3–44.2 N, −3 to 4 E), but the figure only shows `_EXTENT` (41.75–43.75 N, −2.5 to 3.4 E). The colour limits (`nanpercentile(g_d, 98)` and `nanpercentile(|g_z|, 98)`) therefore include cells that are never drawn. Also, the bins start at `lat.min()`/`lon.min()`, not on a 0.25° grid, so the arrow cells do not line up with the tick marks. Fix: crop the events to `_EXTENT` before gridding, or compute the percentiles only on cells inside it.
- **[Low]** Lines 116, 128: if the merge on `publicId` returns no rows (wrong `--before`/`--after` files, or catalogues with no IDs in common), `d3.max()` raises an unhelpful `ValueError: zero-size array`. Fix: raise a clear error when `len(m) == 0`.

### complem_figures/error_maps.py
- **[Low]** Line 337 (`--split` branch): the panel labels were renamed to ERH / ERZ (line 255), but the colour bar on the split pages is still `f'Median {column.upper()} (km), …'`. So `<name>_erv` shows "ERZ" on the panel and "Median ERV" on its colour bar. Fix: use the same `{'erh': 'ERH', 'erv': 'ERZ'}` mapping for the colour bar label.

### complem_figures/cross_section_panels.py
- **[Low]** Line 211 (`_read_traces`): `for line in open(path)` never closes the file. `fault_crossings` reads both trace files again for every panel, so each run leaves several file handles open. Fix: use `with open(path) as fh:`.
- Checked: the line-segment intersection in `fault_crossings` (the `t`/`u` parameters) is correct, and `_project` is called for the rejected events only after `data` has already been loaded, so the shared `cross.dat` file is not overwritten before it is read. Nothing to fix.

### Other files
- `network_history.py`: `has_arrival_in_window` and `bisect_left` are correct for inclusive windows and open-ended windows (`end=None`), and nothing still uses the removed `nets_with_picks`. One caveat, not a code defect: the five XX/"year"-precision deployments use calendar-year placeholder windows, so whether their bars are filled now depends on how accurate those dates are.
- `event_maps.py`, `temporary_network_impact.py`, scale-bar-only files, `workflow_diagram.py`: no issues found.

## Summary
11 files reviewed, 5 issues found (1 Medium, 4 Low).

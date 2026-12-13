# Weekly Code Audit — 2026-12-13

## Files reviewed
- complem_figures/ign_ldg_full_comparison.py (new, 43e61ac)
- complem_figures/workflow_diagram.py (257e513, 90ae52a)

## Findings

### complem_figures/workflow_diagram.py
- **[Medium]** Lines 165–180 (`_decision`) + 202–211 (`_rescale`): the diamond decision markers and their centring are only right at the default `--width-cm 17.4`.
  1. `_decision` measures the text extent with `get_window_extent` **before** `_rescale` runs. At that point the font is still at its unscaled size, but the figure has already been sized at `W * scale`. For any `scale != 1` the measured width in data units is therefore `true_width / scale`, so a centred decision line (e.g. stage 3 and stage 7) ends up shifted left (`scale < 1`) or right (`scale > 1`) by `(1/scale − 1) · width / 2`.
  2. `_rescale` scales `linewidth` on `ax.lines`, but not `markersize` or `markeredgewidth`. The `ms=3.4` / `mew=0.7` diamonds keep their absolute size while all the text around them scales.

  Fix: in `_decision`, divide the measured width by the future scale, or do the centring after `_rescale`. In `_rescale`, add `line.set_markersize(line.get_markersize() * s)` and the same for `markeredgewidth`.
- The phase thresholds shown in the diagram match the code: `< 4 phases` (`LOCMETH ... 4` in `generate_regional_runfiles.py:364`) and `< 6 phases` (`LSPHSTAT NRdgsMin = 6`). Nothing to fix.

### complem_figures/ign_ldg_full_comparison.py
- **[Medium]** Lines 13–15, 68, 148–172: the docstring and comments say events are paired with "the strict test of the fusion stage", but the code reproduces only the 2 s / 15 km part of it.
  - Strict matching in `fuse_bulletins.py:413-425` also requires `|ΔM| ≤ 1.5` when both magnitudes are ML LDG/OMP. This script has no magnitude test.
  - The fusion ranks candidates by a weighted time+distance cost (`_ALPHA`). This script ranks them by time difference alone.

  So the 4 169 pairs in Fig. 1.3 are not guaranteed to be the pairs the fusion made. Either add the magnitude condition and the same cost ordering, or reword the docstring as "2 s / 15 km, closest in time first (no magnitude test)".
- **[Low]** Lines 182–183 (`_nice_max`): if every value falls outside a histogram range, `counts.max()` is 0, so `ymax` is 0. GMT then gets `region=[..., 0, 0]` and fails with an obscure error. This can happen in panel (d) with custom `dz_range`, or on a small pair of bulletins. Fix: `max(..., step)`.
- **[Low]** Lines 254–258: the first `pg.config(...)` is a global call, not a `with` block. If another module imports `generate_figure`, the fancy frame, fonts and grid pen stay active for every later PyGMT figure in that process. Use a `with pg.config(...)` block around the figure.
- **[Low]** Lines 259–261, 336–339: the temporary CPT is written to the project root (`.ign_ldg_full_comparison.cpt`). It is removed only on success, so any exception between makecpt and savefig leaves it there, and two concurrent runs share it. Fix: use `tempfile`, or wrap the cleanup in `try/finally`.
- **[Low]** Lines 239–241: each bulletin is read and parsed twice, once by `read_bulletin` for the maps and once by `_read_events`. For the large OMP/GLOBAL files this doubles the I/O. Fix: read once and derive both frames. A secondary point: `n_events` counts the whole file, while panels (c)–(e) use only the events inside the region.
- **[Low]** Lines 296–297: the y label `'Events per 0.5 km'` is hard-coded. It is wrong whenever `depth_range[2]` is not 0.5. Fix: build it from `p.depth_range[2]`.

## Summary
2 files reviewed, 7 issues found (2 Medium, 5 Low).

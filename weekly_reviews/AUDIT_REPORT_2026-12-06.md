# Weekly Code Audit — 2026-12-06

## Files reviewed
- complem_figures/workflow_diagram.py (commit b1f48fc — event-ID join shown in stages 3 and 7)

## Findings

### complem_figures/workflow_diagram.py
No issues found. Checked:
- `heights[11]` raised 0.65 → 0.95: it is consumed only by `_stack_main` and the `p7` box, so every later y-position (final box, inventory-bus arrow to `p7.left`) and the figure height `H` follow automatically.
- The inlined stage-7 box reproduces `_process()` (same `_rect` role, label x-offset +0.25, badge position) with the label at `y − 0.15` and the grey sub-line at `y + 0.22`; with `ax.set_ylim(H, 0)` (inverted axis) this puts the name above the sub-line, as intended, both inside the 0.95-tall box.
- "Unified bulletin + event IDs" (28 chars) is the same length as the existing "Hypocenters + location PDFs" label in an identical `data_w` box, so no new overflow risk.
- The `--horizontal` slide version is intentionally not updated; this is documented in `.claude/rules/complem_figures.md`.

Not render-verified in this run (matplotlib is not installed in the audit container).

## Summary
1 file reviewed, 0 issues found.

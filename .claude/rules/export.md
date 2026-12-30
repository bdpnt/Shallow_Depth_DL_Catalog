---
paths:
  - "final_steps.py"
  - "NLL_run/export_quakeml.py"
  - "NLL_run/crop_quakeml.py"
  - "NLL_run/quality_flags.py"
  - "complem_figures/seismicity_3d.py"
  - "complem_figures/cross_section.py"
---

# Stage 7 — Final Bulletin Export

**Counts** are those of the final run (`ssst_run2`, 28–30 December 2026) unless a date or another run is given: 79 411 events out of stage 2, 75 925 after stage 3's area filter and de-duplication, 57 849 events / 1 339 727 picks in `GLOBAL.obs` before the 80 km cut (542 971 picks removed by it), 51 692 events after NLL, 47 126 after SSST. The memory use and `read_events` timings below come from the August export (46 224 events).

### 7. Final Bulletin Export
Last stage, run after `run_SSST.py`. Merges `obs/SSST_result.obs` (magnitudes + picks) and `RESULT/SSST_result.csv` (full-precision hypocentres + PDF metrics) on `publicId` into `RESULT/FINAL.xml`, a QuakeML 1.2 bulletin.

- **`final_steps.py`** — orchestrator; the post-SSST finalization stage. Currently one step, further steps get appended as `[n/N]`.
- **`NLL_run/export_quakeml.py`** — the export. All 47 126 events, all 1 016 098 picks. ~5 min, ~3.4 GB peak RAM, ~0.91 GB output. Serializes in chunks of 5 000 events and splices the bodies into one file (obspy has no streaming QuakeML writer).
  ```bash
  python final_steps.py
  python NLL_run/export_quakeml.py --obs obs/SSST_result.obs --csv RESULT/SSST_result.csv \
      --inventory stations/GLOBAL_inventory.xml --output RESULT/FINAL.xml
  ```
- **Two origins per event.** The preferred origin is the PDF expectation (`pyr:locationEstimator = "expectation"`), carrying the time, the `OriginQuality`, the `OriginUncertainty` + ellipsoid and the arrivals — all of which NLLoc evaluated at that point. The maximum-likelihood hypocentre rides along as a second origin (`smi:pyrenees/origin/<pid>/maxlike`, `pyr:locationEstimator = "maximum_likelihood"`) with lat/lon/depth and a reconstructed time, and **deliberately no quality, no uncertainty and no arrivals** — those belong to the expectation, and repeating them under the mode would restore the very mismatch this arrangement removes (§4). Emitted only when the CSV carries `maxlike_*`.
- Each event carries `pyr:usable` = `Ψ ≥ −2` **and** `η < 0.10` **and** `RMS ≤ 1 s` **and** metrics present (`n_scat`, `Psi` and `eta` all non-empty; `NLL_run/quality_flags.py`), plus `pyr:rejectReason` (`psi_overconfident` / `eta_secondary_peak` / `high_rms` / `no_pdf_metrics`) and the fields `nScat`, `C68`, `C68SigmaN`, `Psi`, `eta`. 8 289 events are flagged (17.6 %): 8 259 η, 83 Ψ, 74 RMS, some by several. The RMS limit (2026-12-30) exists because Ψ and η only see the shape of the PDF: 17 of the 74 events above 1 s passed both, up to 48.9 s. The 15 Oct 2026 run had 11 299 flagged (11 223 η, 129 Ψ, 53 both), without that limit. Export refuses a CSV without `Psi`/`eta` or still holding the old `J` (rerun `pdf_metrics.py`). J, the old Ψ = exp(−J), `JNullP95`, `C68Z` and the dip fields are no longer exported.
- Station codes are resolved to real `NET.STA` via inventory `alternate_code`, epoch-aware; when several candidates cover the same date the winner is `station_priority()` from §1 — the merge's own rule, so the permanent network wins and `XX` loses last (decided ~32 300 picks on 48 codes; the log names only `FR.0013`, whose stations both span all time). But the ranking applies **after** the date, not instead of it — 68 of the 84 multi-station codes hold overlapping epochs, but the date alone still settled about 79 % of their picks. For **20 codes** the exported name is therefore a different member of the group than the one GTSRCE took coordinates from: each within 20 m of another member. Everything that re-derives the representative *after* the merge passes the group's code to `station_priority()`, which adds a last term preferring the member whose network matches the code's prefix. That is needed because the in-group elevation fill erases criterion 3 — once a member has inherited the winner's elevation the term goes neutral and the date could hand the group elsewhere — and the prefix is the durable record of who actually won. The merge itself must not pass it: it assigns the codes, so the term would be circular. Resolution is never destructive: every pick keeps `pyr:unifiedCode`, and codes covering several stations also carry `pyr:alternateStations` (the non-chosen ones, **including date-mismatched entries**) as waveform-retrieval fallbacks — ~15% of picks.
- The `pyr:` prefix is bound to `http://shallow-depth-dl-catalog/quakeml/1.0`. QuakeML 1.2's schema is closed, so every non-standard field lives in that namespace; validators skip foreign namespaces, which is why the file still validates.
- `read_events('RESULT/FINAL.xml')` works (August: 46 224 events in 255 s, 0 warnings) but peaks at **~15 GB RAM** — ~2M objects, of which picks+arrivals are 83% (12.5 KB per pick, 55.8 KB per event). So the stage writes the catalog three ways: `FINAL.xml` (everything, ~15 GB), `FINAL_catalog.xml` (all events, picks stripped, measured 2.5 GB / 33 s — the FDSN `includearrivals=false` convention), and `FINAL_<from>_<to>.xml` (5-year calendar periods set by `_SPLIT_YEARS` — delete the old files before changing it, the export does not —, each independently valid; together an exact partition of `FINAL.xml`). Parts are very uneven — `FINAL_2020_2024.xml` holds 41% of all picks and measured 6.0 GB, vs 0.05 GB for 1975-1979. Disable either companion with `--no-catalog` / `--no-parts`.
- **`NLL_run/crop_quakeml.py`** — standalone, not part of `final_steps.py`. Streams an existing `FINAL.xml` and writes the events whose **preferred (expectation) origin** lies in an inclusive lat/lon box to one valid QuakeML file, picks included, usable or not. Flat memory.
  ```bash
  python NLL_run/crop_quakeml.py --output RESULT/FINAL_crop.xml --lat-min 42.5 --lat-max 43.0 --lon-min 0.0 --lon-max 1.0
  ```
- Prefer `lxml.etree.iterparse` for anything that does not need the whole catalog resident; it walks the full file in seconds at flat memory.
- `Mag 0.00` on OMP events (5 210; one more 0.00, from LDG, is a real value) is a placeholder, written through unchanged because magnitudes are recomputed later — do not fit it as data.

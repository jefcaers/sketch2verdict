# Data dependencies

This repository ships **code, object schemas, frozen result cards, and the
pre-registration**. It deliberately does **not** redistribute the large raw
archives (roughly 1.7 GB), because they are third-party datasets with their own
terms of access and because they are regenerable inputs rather than results.
The excluded inputs and where to obtain them are listed below.

## Case 1 — Impact crater (Tookoonooka / Woodleigh)

The falsification step reads observed complete-Bouguer-anomaly grids as
GeoTIFFs:

- `tookoonooka_cba.tif`
- `woodleigh_cba.tif`

These derive from the Australian national gravity compilation (Geoscience
Australia). Place them where `cases/crater/code/falsify.py` and
`woodleigh_diameter.py` expect them (see the `rasterio.open(...)` paths near the
top of each script) and adjust the path if needed.

## Case 2 — Egebjerg buried valleys (Denmark)

Open national archives, accessed through GEUS:

- **GEUS Jupiter** borehole database — lithological logs.
  Source archive used here: `pcjupiter_xl.mdb` (~1.2 GB). https://www.geus.dk/
- **GERDA** geophysical database — SkyTEM soundings
  (dataset 701083 in this study): position, gate, and gate-time tables, plus the
  GERDA/SkyTEM Postgres dumps (~330 MB total).

The Egebjerg scripts read derived CSVs (e.g. `skytem_pos.csv`, `skytem_gates.csv`,
`skytem_gatetimes.csv`, `egebjerg_wells.csv`, borehole/lithology CSVs) from a
local `data/` directory. Record the exact dataset identifiers and access dates
when you download them; the manuscript's data-availability section has a
placeholder for this.

## Case 3 — Ni-Cu magmatic sulphide

Fully synthetic. No external data. Everything needed to regenerate the case is
in `cases/nicu/` (samplers, forward operators, the sealed truth card, and the
prior-objects schema). Realizations regenerate from recorded seeds.

## A note on paths

The scripts were written and run in a single flat compute environment and
therefore contain **absolute paths** (e.g. `/tmp/denmark/...`, `/root/.fonts/...`)
and a few `sys.path.insert(...)` lines. They are preserved verbatim so the code
matches exactly what produced the paper's numbers. To run them elsewhere, edit
the path constants near the top of each script (they are easy to spot) or place
inputs at the referenced locations. See the README for a per-case pointer.

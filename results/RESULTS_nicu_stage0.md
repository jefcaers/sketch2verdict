# RESULTS — Ni-Cu Stage 0 identifiability screen

> **SUPERSEDED by Amendment A1 (2026-07-28).** Priors for H1/H2/H4 were revised by the author and every stage rerun; current numbers are in `RESULTS_nicu_A1_rerun.md`. This file records the pre-A1 run.

*Run 2026-07-27 exactly per `NICU_PREREGISTRATION.md` (frozen before compute). N = 100
realizations/class, seeds scene 60000+j / petro 61000+j / noise 62000+j (+1000 per class index —
the noise-seed family was not fixed in the prereg and is recorded here as a clarification, not an
amendment: it changes no operator, channel, or threshold). 10 class pairs × 4 instrument sets,
5-fold CV Fisher-LDA AUC (per-fold standardization, ridge 1e-6). Figure: `nicu_stage0_matrix.png`;
raw numbers: `nicu_stage0_auc.json`; features: `nicu_stage0_features.npz`.*

## The matrix in one paragraph

Every one of the ten class pairs clears the testability bar (AUC ≥ 0.70) in the JOINT set —
minimum 0.82 (H1 vs H2), eight of ten at ≥ 0.97. Single instruments are more selective, and the
matrix shows the physics doing exactly what the case was designed to show: **each instrument is
blind to a different pair.** EM cannot tell the sill from the tube (0.52 — coin-flip: both present
a large flat-lying conductor sheet at depth); gravity is weakest on the same pair (0.72: similar
tonnage, similar depth) and magnetics likewise (0.76). Magnetics is weakest on blade vs funnel
(0.80: both compact, steep bodies). Everything else exceeds 0.80 nearly everywhere.

| pair | GRAV | MAG | EM | JOINT |
|---|---|---|---|---|
| H1 sill vs H2 tube | 0.72 | 0.76 | **0.52** | 0.82 |
| H1 vs H3 blade | 0.88 | 0.95 | 0.85 | 0.97 |
| H1 vs H4 funnel | 1.00 | 1.00 | 0.99 | 1.00 |
| H1 vs H5 staircase | 0.97 | 0.98 | 0.99 | 0.98 |
| H2 vs H3 | 0.94 | 0.94 | 0.82 | 0.98 |
| H2 vs H4 | 1.00 | 0.99 | 0.98 | 1.00 |
| H2 vs H5 | 0.99 | 0.98 | 0.97 | 0.99 |
| H3 vs H4 | 0.98 | 0.80 | 0.91 | 1.00 |
| H3 vs H5 | 0.85 | 0.88 | 0.98 | 0.98 |
| H4 vs H5 | 0.92 | 0.94 | 0.94 | 1.00 |

Bold = below the 0.60 undecidability line. Reading rule (prereg): ≥ 0.70 testable, ≤ 0.60
weak/undecidable, between = marginal.

## What powers what (channel post-mortem, honest)

- **H1 vs H2 is THE hard pair**, exactly as anticipated in the handoff. A sill and a tube of
  comparable volume at comparable depth are near-twins to every single instrument; only jointly
  (footprint aspect + area interplay) do they reach 0.82. This is the pair to watch in Stage 1:
  if truth is H1 or H2, the honest expectation is that both survive single-instrument tests.
- **H4 funnel is the most identifiable class** (its column is ~1.00 in JOINT): compact vertical
  pipe → small round gravity footprint, weak EM (small conductor at depth: median
  log₁₀(gz/e) = −1.05 vs −2.5 to −2.7 for the sheet classes). Channel 12 (gravity−EM log-ratio)
  carries much of this.
- **H5's separability does NOT come from the pre-registered "decoupling channel"** (feature 11,
  EM-peak-to-gravity-peak offset). Measured: H5 median offset 0.20 km — no larger than any other
  class, because at 200/400 m station spacings and with the jog offset drawn at 200–500 m, the
  staircase's own gravity peak sits close to the ore-bearing jog. What actually separates H5 is
  the amplitude/footprint combination: very strong EM peak (massive ore, σV large) over a very
  small EM area, on a weak-gravity structure. **We record this as a designed channel that
  underperformed** — the feature list stays frozen (no post-hoc additions); the lesson goes to
  the paper: pre-registration catches your own folklore ("the offset finds Voisey's Bay") and
  replaces it with what the physics at survey resolution actually supports.

## Stage-0 verdict (gates for Stage 1)

Per prereg, Stage-1 falsification verdicts will be *interpreted* only along powered axes:

- **Powered (all instruments):** every pair involving H4; H1/H2 vs H5; H2 vs H3.
- **Powered jointly, weak singly:** H1 vs H2 (JOINT 0.82) — testable in the joint set only;
  any single-instrument survival of the wrong twin is *expected*, not a failure.
- **Undecidable axes:** none in JOINT. EM alone is blind on H1–H2 (0.52) → a Stage-2
  certificate will be issued for that instrument-axis if Stage 1 is run per-instrument.

**Checkpoint CP-1 is now open:** review this matrix before authorizing Stage 1
(α = 0.025, N = 120/class, kernel SD/OD on the standardized 12-feature vectors).
Truth card remains sealed (SHA-256 in prereg).

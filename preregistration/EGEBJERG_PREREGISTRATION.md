# PRE-REGISTRATION — Staged falsification workflow (Stage 0 → 1 → 2), Egebjerg

*Frozen 2026-07-27, BEFORE any Stage-0 compute. All downstream runs execute this document.*

## Hypothesis set (v1-vintage definitions — pre-TEM-conditioning; calibrated auxiliaries)

| ID | statement | prior geometry |
|---|---|---|
| H1s | single generation, STRONG: one azimuth family per realization (v1's H1) | az ~ U(0,180) shared ±15° jitter; 2–4 valleys; incision U(50,180) m |
| H1w | single generation, WEAK: one event, multi-orientation allowed | valley layout as H2 (4 az families, 1–2 valleys each) but all generation g=1; incision U(50,180) |
| H2 | four generations (published reading) | az families {160°,60°,110°,10°}; 1–2 valleys/gen; incision U(50,180) |
| H3 | H2 minus the SW ("possible") segment | drop SW-most valley |
| H4 | H2 with a junction terminating | truncate one valley's centreline (p=0.5, as v1) |
| H5 | H2 geometry but DEEP incision allowed | as H2 with incision U(180,320) m |

Engineered contrasts: (H2,H3),(H2,H4) = plan-view existence/connectivity; (H2,H5) = pure deep-geometry
(predicted borehole-blind via censoring); (H1w,H2) = pure generation label (predicted blind to both);
(H1s,H2) = orientation-coupled generation count (open — the matrix decides).

## Frozen auxiliaries (measurement model, not geology)
- Empirical confusion matrix (`confusion_empirical.json`), terrain-relative pre-Q depth (v1 calibrated),
  INFILL_PSAND = 0.25, resistivity prior with re-anchored PREQ 6–16 Ω·m (`resistivity_prior.json`).
- Valley-fill motif template span 0–340 m (accommodates H5 depths; same for ALL hypotheses).

## Observables / feature vectors (per realization)
**Instrument A — boreholes** (real 1,263 Jupiter well locations; confusion noise applied; deep-mask from
observed wells): `[hit_rate, dtb_p50, dtb_p25, dtb_p75, motif_rate, motif_mean]` (geometry+motif set;
sand and #transitions stay excluded per earlier calibration).

> **AMENDMENT A1 (2026-07-27, adopted BEFORE any real-data use; first Stage-0 pass discarded and
> re-run).** The original borehole vector used only scalar summaries, discarding the spatial hit
> pattern that the Stage-1 falsification distance uses (well-by-well comparison) — a Stage-0/Stage-1
> commensurability gap that understates power for spatially-localized hypotheses (H3, H4). Amended
> vector appends four **quadrant-wise deep-well hit rates** (quadrants split at E 555,000 / N
> 6,199,000): `[..., hit_NW, hit_NE, hit_SW, hit_SE]`. No other change; seeds unchanged.
**Instrument B — TEM sections** (3 transects E 554,800/555,600/557,200; observed terrain; DOI-capped;
LCI blur 25 m): `[base_p50, base_p10, base_p25, window_fraction, window_mean, n_valleys_line_a,
n_valleys_line_b, n_valleys_line_c]`. The per-line valley count (NEW channel, pre-registered here) uses
the same rule as the observed extraction: base-of-fill < −20 m elevation over a run ≥ 300 m wide.

## Stage 0 — distinguishability screen (prior-predictive only; no real data)
- N = 100 realizations per hypothesis, seeds 40000+j (scenes), 90000+j (confusion), 9000+j (resistivity).
- Pairwise separability for all 15 pairs × 2 instruments: **5-fold cross-validated Fisher-LDA AUC**
  (pure-numpy, deterministic; features standardized per training fold; NaNs imputed by training-fold median).
- Reading: AUC ≈ 0.5 ⇒ no excess empirical content in this instrument; AUC ≥ 0.70 ⇒ testable;
  0.5–0.70 ⇒ weak power (interpret with caution).
- **R3 fragility slices:** any pair with borehole AUC > 0.60 whose power depends on the motif channel →
  recompute at psand ∈ {0.15, 0.40} (N=60). Any pair with TEM AUC > 0.60 → recompute at blur ∈ {15, 40} m
  (N=60). Power that flips is marked FRAGILE.

## Stage 1 — falsification (only along powered axes)
- Kernel SD/OD (`build_main.sd_od_from_D`), α = 0.025, N = 120 (boreholes) / 100 (TEM) — floor 1/(N+1) < α.
- Verdicts are interpreted ONLY for hypothesis pairs the Stage-0 matrix shows powered in that instrument.
- TEM Stage-1 observable = digitized sections (inversion-space comparison parked as upgrade path).

## Stage 2 — undecidability certificate
- For pairs undecidable in BOTH instruments: report AUC with CIs + the min-envelope invariance argument.
- Constructive sweep: strengthen H2 with per-generation fill-resistivity offset Δρ ∈ {0,10,20,40} Ω·m;
  plot AUC_TEM(Δρ) — the cost-of-boldness curve.

## Checkpoints
CP-1 after Stage 0 matrices (+fragility) — review before Stage 1. CP-2 after Stage 1 — review before Stage 2.

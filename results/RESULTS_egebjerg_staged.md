# Staged falsification workflow (Stage 0 → 1 → 2) — results

*Executed per `PREREGISTRATION.md` (incl. amendment A1, adopted pre-data). Six v1-vintage hypotheses,
calibrated auxiliaries, two instruments. Checkpoints CP-1 (Stage-0 matrices) and CP-2 (Stage-1 verdicts)
reviewed before proceeding.*

## Stage 0 — distinguishability screen (prior-predictive; no real data)
`stage0_matrix_main.png` + fragility slices (psand {0.15,0.40}, blur {15,40} m). Three regimes:

| regime | pairs | boreholes AUC | TEM AUC |
|---|---|---|---|
| powered, both | H1s vs all | 0.73–0.86 | 0.71–0.94 |
| **borehole-blind, TEM-robust** | (H2,H5),(H1w,H5),(H3,H5),(H4,H5) | **0.51–0.65** | **0.83–0.94** |
| blind/weak, both | (H2,H3),(H3,H4),(H1w,H3) | ≤0.58 | 0.58–0.69 |
| borderline (conditional) | (H1w,H2), (H2,H4) | 0.67–0.76 | 0.61–0.75 |

- **Amendment A1** (quadrant hit rates) did NOT rescue (H2,H3): the "SW segment" is not spatially
  anchored across realizations — the wells genuinely cannot see it pairwise. Prediction failure
  documented; the screen, not the intuition, decides.
- (H1w,H2) rose to borderline via the **motif channel** (lithology-mediated → robustness condition
  attached for Stage 1).

## Stage 1 — falsification along powered axes only
`stage1_summary.png`; boreholes N=120 × psand {0.15,0.25,0.40} (paired seeds); TEM N=100, 3 channels
(base, windows, per-line valley counts — observed [2,4,3]).

**Headline (the engineered demonstration):** the wells hand **H2 and H5 identical verdicts at every
psand** (p_SD 0.008 = 0.008, three times) — zero differential on the depth axis, exactly as screened
(AUC 0.51–0.65). **TEM adjudicates the same axis**: observed base-of-fill sits inside the H2-family
(z ≈ ±0.3) and at the shallow edge of H5 (deep-tail z = +1.3, p_OD 0.129) → TEM disfavors
deep-everywhere incision. *A geometry hypothesis 1,263 wells structurally cannot test, tested by 3 EM lines.*

**The bold conjecture dies properly:** H1s rejected by TEM on the robust geometry channels (base
p 0.030, counts p 0.030 — ~1.5 valleys/line vs observed [2,4,3]) while all others pass those channels
(0.10–0.24). In wells H1s flips with psand (survives 2/3) — the original v1 "H1 survives" verdict
exposed as prior-conditional.

**Blind axes stayed silent as pre-registered:** (H1w,H2) identical verdicts; (H2,H3) identical; (H2,H4)
fails the psand-robustness condition. No verdicts issued.

**Flags:** TEM *joint* rejections (all six) are driven by the window channel — suspended (operator
mismatch; inversion-space retest is the named upgrade). Borehole joint rejections of H1w/H2/H3/H5 are
family-level: the v1-vintage prior family is too sparse (counts [2,4,3] vs ~[1.8,1.9,2.3]) — the misfit
the historical v2→v4 loop repaired; the staged demo and the loop are mutually consistent.

## Stage 2 — undecidability certified; boldness priced
`stage2_panel.png`, `stage2_certificate.json`, `stage2_boldness.json`.

- **Certificate** (repeat-CV AUC, 95% CI): (H2,H3) 0.53 [0.50,0.55] / 0.61 [0.57,0.64]; (H3,H4) 0.52 /
  0.63; (H1w,H2) 0.70 [0.65,0.75] / 0.70 [0.66,0.73] — genuinely borderline, motif/fill-mediated.
  References behave: (H2,H5) TEM 0.83 [0.83,0.84]; (H1s,H2) wells 0.84.
- **Boldness sweep — prediction falsified (mine).** Strengthening H2 with per-generation fill-resistivity
  spread Δρ ∈ {0,10,20,40} Ω·m (mean-matched; H1w = one age per realization) does NOT lift AUC_TEM:
  0.58 → 0.55 → 0.55 → 0.61, all ≪ 0.70. **Boldness alone does not buy testability through this
  observable stack** — threshold-geometry features on LCI-smoothed sections cannot register even a
  40 Ω·m per-generation contrast. The Popper remedy needs BOTH a bolder hypothesis AND an observable
  fine enough to price the commitment (raw-gate / inversion-space comparison, or seismic/cores).

## The case in one sentence
The staged workflow measured, before touching data, exactly which hypothesis contrasts each instrument
could adjudicate; Stage 1 confirmed every prediction on real data (wells depth-blind: H2 ≡ H5; TEM
adjudicating depth and killing the bold H1s); Stage 2 certified the remainder undecidable and showed
that even a strengthened generation hypothesis stays untestable until the observable improves — a
complete, pre-registered demonstration of instrument-relative falsifiability.

## Files
`PREREGISTRATION.md` (+A1) · `staged_sampler.py` · `stage0_generate.py` / `stage0_auc.py` →
`stage0_features_*.npz`, `stage0_auc_*.json`, `stage0_matrix_main.png` · `stage1_borehole.py` /
`stage1_tem.py` → `stage1_*.json`, `stage1_summary.png` · `stage2_certificate.py` /
`stage2_boldness.py` → `stage2_*.json`, `stage2_panel.png` · figures via `make_staged_figures.py`.

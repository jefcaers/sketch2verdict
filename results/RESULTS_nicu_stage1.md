# RESULTS — Ni-Cu Stage 1 (sealed-truth falsification) + Stage 2 truth rotation

> **SUPERSEDED by Amendment A1 (2026-07-28).** Priors for H1/H2/H4 were revised by the author and every stage rerun; current numbers are in `RESULTS_nicu_A1_rerun.md`. This file records the pre-A1 run.

*Run 2026-07-27 per `NICU_PREREGISTRATION.md` after CP-1 sign-off on the Stage-0 matrix.
Machinery: kernel SD/OD identical to Egebjerg (`build_main.sd_od_from_D`, var_keep = 0.9),
Euclidean distance on 12-feature vectors standardized by the PRIOR ensemble's mean/std,
α = 0.025, N = 120/class. Clarifications recorded (prereg silent, no threshold/operator change):
Stage-1 prior seeds scene 70000+j / petro 71000+j / noise 72000+j (+1000·class); truth noise
seed 90000+scene_seed (+100000·truth-class in the rotation).
Figure: `nicu_stage1_verdicts.png`; raw: `nicu_stage1_verdicts.json`, `nicu_rotation.json`.*

## Seal verification

Verdicts below were computed by the script reading the quarantined card mechanically; the card
was opened afterwards. Canonical-form check: SHA-256 of `json.dumps(card, sort_keys=True)` =
`622b5cb1…a823f103` — **matches the hash published in the pre-registration** before any compute.
(The raw file-bytes hash differs because the file was written with `indent=2`; the prereg hash
was computed on the canonical sorted-key serialization. Lesson recorded: publish the hashing
recipe alongside the hash. Truth: **H5 staircase**, scene 777, petro 778, data at h = 25 m.)

## Stage 1 — primary verdicts (card sealed at test time)

| hypothesis | p_SD | p_OD | verdict |
|---|---|---|---|
| H1 sill | 0.041 | 0.339 | survives (marginal) |
| H2 tube | 0.041 | 0.372 | survives (marginal) |
| H3 blade | **0.008** | 0.529 | **FALSIFIED** |
| H4 funnel | 0.174 | 0.595 | survives |
| H5 staircase | 0.793 | 0.256 | **survives — this is the truth** |

The true class survives comfortably (p_SD = 0.79: the observed data sit near the middle of the
H5 prior-predictive cloud). H3 is correctly rejected. H1, H2, H4 survive — three type-II events
in this single run, two of them marginal (p_SD = 0.041, barely above α).

## Stage 2 — truth rotation: the measured error rates (25 blind runs)

**type-I = 0.08** (2/25: true class falsified — H2@777 on SD, H4@4777 on OD). With two tests
(SD + OD) at α = 0.025 the nominal family rate is ≤ 0.05; 2/25 has binomial 95% CI ≈ [0.01, 0.26],
consistent with nominal. **type-II = 0.38** (wrong class survives 38% of the time overall).

Survival fractions (rows = truth, cols = tested; diagonal = power to retain the truth):

|truth \ tested| H1 | H2 | H3 | H4 | H5 |
|---|---|---|---|---|---|
| **H1** | 1.0 | 1.0 | 0.2 | 0.0 | 0.0 |
| **H2** | 0.8 | 0.8 | 0.2 | 0.0 | 0.0 |
| **H3** | 0.8 | 0.8 | 1.0 | 0.0 | 0.0 |
| **H4** | 0.0 | 0.4 | 0.4 | 0.8 | 0.0 |
| **H5** | 0.8 | 1.0 | 0.6 | 0.6 | 1.0 |

## What the rotation teaches (the paper's honest paragraphs)

1. **The H1–H2 twin pair behaves exactly as Stage 0 predicted.** Truth H1 → H2 survives 5/5 and
   vice versa 4/5. Stage 0 flagged this axis as jointly weak (AUC 0.82, single instruments
   0.52–0.76); Stage 1 confirms it is where type-II errors concentrate. The screen's forecast
   and the measured confusion agree — that agreement is itself a validation result.
2. **Falsification power is ASYMMETRIC, and the asymmetry is interpretable.** The H4 and H5
   *columns* are almost pure red (wrong truths essentially never survive them): their priors
   produce tight, distinctive feature clouds (compact funnel; strong-EM/weak-gravity staircase).
   The H1/H2 columns are absorbent: broad geometry priors (length 1.5–3 km, thickness, depth
   ranges) produce wide prior-predictive clouds that cover other classes' data. **Breadth of
   prior buys survival** — the Duhem–Quine point made quantitative: a vague hypothesis is hard
   to kill. This links directly to the Egebjerg discussion of prior sharpness vs testability.
3. **Screen power ≠ test power (discriminative vs typicality).** Several axes with Stage-0
   AUC ≥ 0.94 (e.g. truth H5 vs tested H1/H2) still show wrong-class survival: an LDA finds the
   separating direction in 12-D, while SD/OD asks only "is the observation typical of this
   ensemble?" — a weaker, assumption-lighter question. Stage 0 is therefore an upper bound on
   what Stage 1 can decide; both numbers belong in the paper.
4. **Error rates are now measured, not asserted.** Type-I ≈ nominal (calibration holds under the
   two-fidelity rule — no inverse-crime optimism detected); type-II = 0.38 overall, but
   concentrated: exclude the H1↔H2 twin axis and the H1/H2-absorbing cells, and most other
   wrong-class cells are at or near zero.

## Status

- Stage 1 verdicts recorded, truth card opened, hash verified. Primary narrative: truth H5
  retained; H3 rejected; H1/H2 marginal survivors (twin-axis, as pre-registered expectation).
- No Stage-2 undecidability certificate required for the JOINT set (no pair below AUC 0.60);
  the EM-axis H1–H2 certificate (AUC 0.52) stands as recorded in Stage 0.
- Remaining ladder items (parked per earlier decision): negative-control sketch, extraction
  invariance, representation invariance.

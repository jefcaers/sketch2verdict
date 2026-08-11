# RESULTS — Amendment A1 full rerun (supersedes the pre-A1 numbers)

*Run 2026-07-28. Amendment A1 (documented in `NICU_PREREGISTRATION.md`): author revision of the
H1, H2, H4 geometry priors after review of the 3-D prior realizations. H1: ore sheet subordinate
and contained in the sill (footprint fraction 0.35–0.6, was 0.8); disseminated zone now a
contained lens. H2: tube cross-section near-circular (b = a·U(0.75,1.0)); floor arc replaced by
an elongate massive ellipsoid inside the tube (~5–20 Mt excess). H4: nested shells re-centred
into the lower funnel, radii capped at 0.35 of the local cone radius. H3, H5, truth card,
channels, operators, noise, α, N, seeds all unchanged. v1 samplers kept as
`nicu_samplers_v1.py`. Everything below is the full rerun.*

## Stage 0 (post-A1)

All 10 pairs remain testable in JOINT (min AUC 0.86, sill–tube). The twin-pair blindness moved
instruments: pre-A1 the EM was blind on sill–tube (0.52); post-A1 the contained compact ore body
gives the tube a distinct EM character (0.71) and gravity separates better (0.85), while
**magnetics is now the near-blind axis (0.58)** — both classes present similar ribbon-shaped
susceptibility volumes once the ore geometry no longer controls the map shape. Blade–funnel on
magnetics stays weakest-but-powered at 0.81.

| pair | GRAV | MAG | EM | JOINT |
|---|---|---|---|---|
| H1–H2 | 0.85 | **0.58** | 0.71 | 0.86 |
| H1–H3 | 0.82 | 0.89 | 0.83 | 0.96 |
| H1–H4 | 1.00 | 0.96 | 0.90 | 1.00 |
| H1–H5 | 0.97 | 0.99 | 0.90 | 0.99 |
| H2–H3 | 0.90 | 0.91 | 0.92 | 0.99 |
| H2–H4 | 1.00 | 0.97 | 0.90 | 1.00 |
| H2–H5 | 0.99 | 0.98 | 0.82 | 0.99 |
| H3–H4 | 0.99 | 0.81 | 0.94 | 1.00 |
| H3–H5 | 0.85 | 0.88 | 0.98 | 0.98 |
| H4–H5 | 0.92 | 0.94 | 0.90 | 1.00 |

## Stage 1 primary (sealed truth H5, unchanged)

| hypothesis | p_SD | p_OD | verdict |
|---|---|---|---|
| H1 sill | 0.231 | 0.099 | survives |
| H2 tube | 0.041 | 0.264 | survives (marginal) |
| H3 blade | **0.008** | 0.529 | **FALSIFIED** |
| H4 funnel | 0.380 | 0.785 | survives |
| H5 staircase | 0.793 | 0.256 | survives — truth |

Same qualitative outcome as pre-A1; H1 moved from marginal (0.041) to comfortable (0.231),
consistent with its cloud shifting once the oversized ore sheet no longer dominated its
gravity/EM character.

## Rotation and negative control (post-A1)

Type-I 0.08 (same two events: H2@777 on SD, H4@4777 on OD). Type-II 0.41 (was 0.38); the
absorbent columns are still H1 and above all H2 — the near-circular tube prior spans a wider
volume range (a up to 350 m with b coupled), so its prior-predictive cloud stays broad.
Survival matrix (rows = truth, /5): H1 → [5,5,3,0,0]; H2 → [3,4,1,0,0]; H3 → [2,3,5,0,0];
H4 → [2,5,2,4,0]; H5 → [4,5,3,3,5].

Negative control improved to **24/25 rejections** (was 23/25); the sole survivor is the weakest
blanket draw against the H2 ensemble at p = 0.033. The diagnosis is unchanged and sharper:
prior breadth, concentrated now in H2, is the single source of type-II leakage.

## Reading

A1 is the author-fidelity loop operating on priors instead of sketches: the geologist looked at
what the sampler drew, said "that is not my hypothesis" three times, and the corrections were
applied and everything rerun under the frozen protocol. The verdict structure survived the
amendment (truth retained, H3 rejected, twin pair weak), which is itself evidence the case's
conclusions are not artifacts of one sampler quirk. The instrument-level story DID change
(EM-blind → MAG-blind on the twin pair) — a concrete demonstration of why Stage-0 screens must
be rerun after any prior amendment rather than reasoned about.

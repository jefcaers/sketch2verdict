# PRE-REGISTRATION — Ni-Cu synthetic case (Stage 0 → 1 → 2 + truth rotation)

*Frozen 2026-07-27, BEFORE any Stage-0 compute. All downstream runs execute this document.
Grammar: `nicu_prior_objects.json` (5 classes from Barnes et al. 2016 Figs 4–5).*

## Domain & fidelities
4 × 4 km, depth 0–1.5 km. **Two-fidelity rule (no inverse crime):** prior/test forwards on h = 50 m
voxels; TRUTH data generated on h = 25 m voxels with the same physics kernels, then noise added.
Intrusion centres U(1300, 2700) m in x,y; strike azimuth U(0°, 180°); class parameters per grammar.

## Instruments & noise (frozen)
| instrument | stations | noise |
|---|---|---|
| gravity gz | 21×21 grid, 200 m | σ = 0.05 mGal additive |
| TMI (induced; B₀ = 55,000 nT, I = 70°, D = 0°) | 21×21 grid, 200 m | σ = 2 nT additive |
| EM proxy (late-time σV vertical-dipole kernel, conductor cells σ > 1 S/m) | 11×11 grid, 400 m | 5% multiplicative + floor = 0.5% of that survey's max abs value |

EM operator honesty flag: the proxy e(s) = Σ σ_c V_c (2z_c² − x² − y²)/r⁵ is a DECLARED crude
rung-1 operator; identical operator (different fidelity) for truth and priors. Full TDEM is the
declared upgrade rung.

## Channel list (12 features per realization; frozen)
Gravity map: [1] log₁₀ max gz, [2] area above 0.3 mGal (km²), [3] aspect ratio (second moments of
thresholded map), [4] sharpness = max|∇gz| / max gz.
TMI map: [5] log₁₀ max |ΔT|, [6] area above 20 nT, [7] aspect.
EM map: [8] log₁₀ max e, [9] area above 50% of peak (km²), [10] aspect.
Cross-instrument: [11] offset between EM peak and gravity peak (km — the H5 decoupling channel),
[12] log₁₀(max gz) − log₁₀(max e).
Instrument sets: GRAV = {1–4}, MAG = {5–7}, EM = {8–10}, JOINT = {1–12}.

## Stage 0 — identifiability screen (prior-predictive only)
N = 100 realizations/class; seeds: scene 60000+j, petrophysics 61000+j (j = 0..99, offset +1000
per class index). All 10 class pairs × 4 instrument sets: **5-fold cross-validated Fisher-LDA AUC**
(pure numpy; per-fold standardization; ridge 1e-6). Reading: AUC ≥ 0.70 testable; ≤ 0.60
weak/undecidable; report full matrix. Checkpoint CP-1: review matrix before Stage 1.

## Stage 1 — falsification (after CP-1)
Kernel SD/OD (`build_main.sd_od_from_D`, Euclidean distance on standardized 12-feature vectors),
α = 0.025, N = 120/class (floor 1/(N+1) < α). Verdicts interpreted only along Stage-0-powered axes.

## Stage 2 — undecidability certificates + truth rotation (the validation deliverable)
For pairs blind in ALL instruments: AUC + CI certificate. **Truth rotation:** 5 classes × 5 seeds
(scene seeds 777, 1777, 2777, 3777, 4777; +1 per class petro) = 25 blind runs → measured
**type-I** (true class rejected) and **type-II** (wrong class survives) rates at α = 0.025.

## Sealed truth (primary narrative run)
The primary truth card is sealed in `truth_card_SEALED.json`; its SHA-256 is published here BEFORE
any compute: **622b5cb17bc5bf65664f2301ccad84de600a3b79be86c454ee59a8b5a823f103**.
The card is opened only after the primary Stage-1 verdicts are recorded.

## Honesty flags
Synthetic verdicts characterise the METHOD under these declared operators/noise, not any real
deposit. EM proxy is crude by design and identical across truth/prior (fidelity differs).
Petrophysics literature-generic. Feature list frozen here; any addition = amendment with rerun.

## AMENDMENT A1 (2026-07-28) — author revision of three class priors; full rerun

Author review of the 3-D prior realizations requested geometric corrections, applied to the
samplers and rerun through every stage (the amendment rule in action):
- **H1 sill:** massive base sheet shrunk to a subordinate body inside the sill footprint
  (fraction U(0.35, 0.6) of the sill semi-axes, was 0.8); disseminated zone changed from a
  one-layer sheet to a contained ellipsoidal lens. The gabbro sill is now the dominant object.
- **H2 tube:** cross-section made near-circular (b = a·U(0.75, 1.0), was independent b);
  floor arc sheet replaced by an elongate massive ellipsoid resting on the tube floor,
  contained in the tube (ore excess mass ~5–20 Mt).
- **H4 funnel:** nested ore shells re-centred into the lower funnel (z = base − 0.3·height)
  with radii capped at 0.35 of the local funnel radius, so the ore body lies inside the cone.
- H3, H5 unchanged. Truth card unchanged (H5; hash still valid). Channels, operators, noise,
  α, N, seed families unchanged. v1 samplers preserved as `nicu_samplers_v1.py`.
Rerun: Stage 0, Stage 1 primary, truth rotation, negative control. Post-A1 results supersede
the originals; original result files retained in the repository history.

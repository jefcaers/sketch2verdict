# Infill-sandiness calibration — result

## What was done
1. Measured observed sand fraction (deep wells): median **0.20**, mean 0.32, IQR [0, 0.5] (broad).
2. Added a continuous infill sand knob `INFILL_PSAND` to the valley motif and swept it
   (`calib_infill.py`).
3. Found sand fraction is **cover-blanket-dominated and structurally uncalibratable**: the ensemble
   sand-fraction median saturates at ~0.14→0.17 across psand 0.10→0.90, never reaching the observed
   0.20, and the observed distribution is broad/bimodal while the model's is tight. → **excluded the
   sand channel from the joint** (a prior-dominated, non-robust channel — the cousin of the already
   quarantined `#transitions`). Verdict now rests on GEOMETRY: hit-map, depth-to-base, incision motif.
4. Set psand = 0.25 (moderate, GEUS-consistent) and tested verdict robustness across psand
   ∈ {0.15, 0.25, 0.40}.

## The decisive result — verdict splits by what boreholes can robustly see

| Hypothesis | psand 0.15 | psand 0.25 | psand 0.40 | robust? |
|---|---|---|---|---|
| H1 single generation | survives | survives | falsified | **no** (flips) |
| H2 four generations | survives | falsified | falsified | **no** (flips) |
| **H3 SW segment absent** | **falsified** | **falsified** | **falsified** | **YES** |
| **H4 junction terminates** | **falsified** | **falsified** | **falsified** | **YES** |

(values = joint p_SD, geometry channels; see `borehole_robustness.png`.)

**H3 and H4 are robustly FALSIFIED across the entire infill-prior range.** These are existence and
connectivity verdicts carried by hit-map + depth-to-base geometry, which do not depend on infill
sandiness — the observed wells record valley material where H3 says there is none, and record a
configuration inconsistent with the H4 termination. These are trustworthy borehole falsifications.

**H1 vs H2 (generation count) is NOT robustly decidable from boreholes.** The only borehole channel
that senses cross-cutting — the incision-motif frequency — requires sand couplets and is therefore
confounded with infill sandiness (it flips the verdict as psand changes). Counting valley
generations from wells alone is not defensible here; that adjudication must come from the EM
geometry (resistive-window stacking), not lithology.

## Bottom line
The calibration converted a prior-sensitive muddle into a clean, honest statement:
- **Robust borehole falsifications:** H3 (the "possible" SW segment does not-not-exist — it IS
  present in the wells) and H4 (the junction does not terminate as posited).
- **Beyond boreholes:** H1 vs H2 generation count — hand to the EM rung.

Files: `calib_infill.py`, `infill_calibration.json`, `borehole_robustness.png`,
`make_robustness_figure.py`, `verdicts_geom_psand025.json` (canonical), `verdicts.json` (=canonical).

# Egebjerg borehole-rung falsification — calibrated results

**Pipeline:** curvilinear-valley grammar forwarded at **1,263 real Jupiter wells** (215
deep/informative) → Level-A summaries → distance-based **kernel SD/OD**, N=120/hypothesis,
α=0.025. Two calibration steps vs the first pass:

1. **Empirical confusion matrix** from 1,235 close well pairs (<50 m). Near-twin logs agree only
   ~51–55% on till/sand/clay; the well-supported rows are used empirically. The PREQ row (only 39
   close-pair bins) is regularized to conservative diagonal-dominant. Note: close-pair disagreement
   includes real lateral facies change, so it is an **upper bound** on pure misclassification —
   conservative (harder to falsify), the safe direction. Standout empirical finding: when one log
   calls pre-Quaternary, its near-twin calls glaciolacustrine clay 72% of the time — the
   Palaeogene-vs-glaciolacustrine clay ambiguity (and raft trap) measured directly.
2. **Pre-Quaternary surface fixed to depth-below-terrain** (was absolute elevation — a real bug for
   the E-Jutland uplands). Calibrated to the observed median depth-to-base (37.5 m). Ensemble
   depth-to-base now matches observed.

## Verdicts (pre-registered joint, α=0.025)

| Hypothesis | joint p_SD | joint p_OD | verdict |
|---|---|---|---|
| **H1 single generation** | 0.03 | 0.59 | **survives** |
| H2 four generations (published) | 0.008 | 0.93 | **FALSIFIED** |
| H3 SW segment absent | 0.008 | 0.48 | **FALSIFIED** |
| H4 junction terminates | 0.008 | 0.84 | **FALSIFIED** |

**Direction of the result:** the boreholes favour the SINGLE-generation configuration and reject the
multi-generation ones. Drivers (per-channel p_SD): **sand fraction** (H2/H3/H4 = 0.01–0.02, H1 =
0.05) and **incision motif** (H4 = 0.03, H2 = 0.06). Observed motif-rate (0.15) and sand fraction
sit with H1 (motif 0.20), not with the four-generation grammars (motif 0.24–0.25, sandier fill).

**The geological tension this exposes:** observed wells have a HIGH thick-Quaternary hit-rate (0.87)
yet LOW sand fraction — i.e., the thick fill is more clay/till than the sandy meltwater couplets the
multi-generation motif deposits. Either the real infill is clay/till-dominated (not sandy), or there
are fewer generations than four, or both.

## CAVEATS — why this is PROVISIONAL, not a geological verdict yet

- **The falsification is prior-sensitive.** The sand-fraction driver depends on how sandy the
  multi-generation infill motif was specified. If the true infill is clay/till-dominated (GEUS
  Bull. 20 says "primarily till and glaciolacustrine clay, coarse meltwater deposits also occur"),
  then the multi-generation grammar is over-sandy and the rejection is partly a prior artifact, not
  geology. **Action: re-elicit the infill-lithology proportions from the literature before treating
  H2/H3/H4 rejection as real.** This is exactly a falsify→revise loop entry point.
- **Azimuths are still assumption**, not fit to the published map.
- **Preferential siting is unmodeled** (informative sampling, §2.3): observed deep water wells are
  sited over valleys → observed hit-rate (0.87) exceeds every ensemble (0.63–0.73). The hit channel
  is therefore not yet a clean discriminator.
- **#transitions channel still floors all four** (over-resolution, §4) and remains correctly
  quarantined from the joint.

## Bottom line
The calibrated borehole rung now *discriminates* (1/4 survive) where the first pass could not — the
empirical confusion + terrain-relative pre-Q were the difference. But the multi-generation rejection
hinges on the infill-sandiness prior and must be (a) hardened by re-eliciting infill proportions and
(b) corroborated by the TEM rung, which sees the deep geometry and generation count via resistive
windows that the censored boreholes cannot. Proceeding to TEM.

Files: `valley_sampler.py`, `build_main.py`, `calib_confusion.py`, `confusion_empirical.json`,
`make_figure.py`, `verdicts.json`, `verdict_borehole_rung.png`.

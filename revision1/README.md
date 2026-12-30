# Revision 1: reruns with larger ensembles

Results and scripts behind the revised manuscript. Where they differ from the
files in `cases/*/frozen_results/`, which record the first runs, the revised
manuscript uses the numbers in this folder.

| Result file | Content | Script |
|---|---|---|
| `crater_pvalues_check.csv` | crater p-values, N = 60 (first run, reproduced) | `crater_N2000_and_auc_thresholds.py` |
| `crater_pvalues_N2000.csv` | crater p-values, N = 2000, and share of ensembles of 100 that reject | same |
| `auc_threshold_sensitivity.csv` | separable pairs for AUC thresholds 0.65 to 0.90 | same |
| `borehole_stability.csv` | Egebjerg borehole test, N = 120 and N = 480, three sand fractions | `borehole_setup.py`, `bh_mod.py`, `borehole_stability.py` |
| `tem_leave_one_section_out.csv` | Egebjerg TEM test with one section removed, N = 100 and N = 500 | `loso_mod.py`, `tem_ensembles.py`, `tem_leave_one_out.py` |

`figures_all_R1.py` draws the figures and `sketches_R1.py` the sketch pages.

These analyses were not pre-registered. The pre-registered TEM test has a third
feature, the resistive windows. With it all six hypotheses are rejected; the
manuscript reports this. The Egebjerg pre-registration was written after earlier
tests on the same wells and sections.

The scripts are kept as they were run. They contain absolute paths and read the
work folder from the environment variable `CS_WORKDIR`. Edit both to run elsewhere.

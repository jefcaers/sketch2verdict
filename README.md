# From sketch to verdict

Code, object schemas, and pre-registration for the paper

> **From sketch to verdict: testing geological hypotheses with object priors, forward modeling and calibrated falsification**
> Jef Caers and Peng Li — Department of Earth and Planetary Sciences, Stanford University
> Under revision for *Computers & Geosciences*. The reruns of the revision are in [`revision1/`](revision1/).

A geologist's sketch states a hypothesis. This repository turns that
sketch into an object-based prior distribution, forward-models the survey it
predicts, and tests each competing hypothesis under a staged falsification
protocol. Three cases are included: a buried impact crater (a worked example
with synthetic models and observed gravity), the Egebjerg buried-valley system in Denmark (open borehole and
airborne-electromagnetic archives), and a sealed-truth Ni-Cu magmatic-sulphide
synthetic used to measure the protocol's own error rates.

## The method in one paragraph

Each hypothesis sketch is transcribed into a small **object schema** (objects,
relations, parameter ranges, and a data-constrained/interpretive flag per
element). A **sampler** draws object geometries and petrophysical properties
from the schema to build 3-D property models. **Forward operators** (gravity,
magnetics, electromagnetics, borehole facies logging) predict the survey. The
comparison is staged:

- **Stage 0 — identifiability screen.** From prior predictions alone, a
  cross-validated AUC says whether a survey can tell two hypotheses apart at all
  (threshold 0.70). Screening comes *before* the data are used.
- **Stage 1 — falsification.** Each hypothesis is scored against the observation
  with two distances — a **score distance** (SD, Mahalanobis inside the
  ensemble, with the sample mean and covariance) and an **orthogonal distance** (OD, residual off the manifold the
  ensemble spans). Each becomes an empirical p-value; the hypothesis is
  falsified when `min(p_SD, p_OD) < alpha` (here `alpha = 0.025`).
- **Stage 2 — undecidability.** When the screen finds a pair inseparable, that
  pair receives an explicit certificate rather than a verdict.

A **truth-rotation** harness rotates the true class through every hypothesis and
several seeds to measure type-I and type-II error rates against the nominal
level.

## Repository layout

```
method/                     shared figure style (pubstyle.py)
cases/
  crater/                   Case: buried impact crater (Tookoonooka / Woodleigh)
    code/                     SDF object prior + gravity forward; falsification; diameter test
    schemas/                  impact_scene_grammar.json + prior-object schemas
  egebjerg/                 Case: Egebjerg buried valleys (Denmark)
    code/                     valley-grammar sampler; borehole rung; SkyTEM forward + rungs; calibration
    schemas/                  prior objects (converged); resistivity prior; SkyTEM system; confusion matrix
    sections/                 three TEM sections digitized from Christensen (2022)
    frozen_results/           borehole & TEM verdicts, calibration, corroboration (the numbers behind the tables)
  nicu/                     Case: Ni-Cu magmatic sulphide (sealed-truth synthetic)
    code/                     object samplers; gravity/mag/EM forwards; Stage 0; Stage 1 + truth rotation
    schemas/                  nicu_prior_objects.json + truth_card_SEALED.json
    frozen_results/           screen, verdicts, truth rotation, negative control
figures/                    figure generators for the manuscript
sketches/                   hypothesis-sketch generators, drawn digitally (SVG)
preregistration/            frozen Ni-Cu and Egebjerg pre-registrations
revision1/                  reruns with larger ensembles (results + code)
DATA.md                     external data dependencies (not redistributed here)
```

## Install

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Core stack: NumPy, SciPy, Matplotlib, Pillow. Case 1 additionally needs
`rasterio` (to read the observed gravity GeoTIFFs); Case 2 needs `empymod` (the
1-D SkyTEM forward).

## Reproducing each case

The Ni-Cu case regenerates from recorded seeds with no external downloads. The
crater case needs two gravity grids and the Egebjerg case needs the open national
archives, all listed in [`DATA.md`](DATA.md).

**Case 3 — Ni-Cu (fully self-contained; the fastest way to see the method run):**

```bash
cd cases/nicu/code
python nicu_stage0.py        # identifiability screen (AUC matrix) -> nicu_stage0_auc.json
python nicu_stage1.py        # sealed-truth Stage-1 run + truth rotation (type-I / type-II rates)
```

**Case 1 — Crater** (needs the two CBA GeoTIFFs from `DATA.md`):

```bash
cd cases/crater/code
python build_prior.py        # sample the prior, forward to gravity
python falsify.py            # SD/OD verdict of the observed anomaly vs the prior cloud
python woodleigh_diameter.py # 40/70/120 km diameter families (the undecidability axis)
```

**Case 2 — Egebjerg** (needs GEUS Jupiter + GERDA data from `DATA.md`):

```bash
cd cases/egebjerg/code
python calib_confusion.py    # empirical facies confusion matrix from close well pairs
python calib_infill.py       # calibrate the infill sand-fraction prior
python build_main.py         # borehole rung: SD/OD verdicts + p-values
python tem_build.py H2       # forward the grammar through the SkyTEM operator (per hypothesis)
python tem_verdict.py        # EM and joint borehole+EM verdicts
```

The `frozen_results/` and `schemas/` JSON files let you check any published
number without rerunning the forwards.

## Important: paths and provenance

These scripts are the **actual code that produced the paper's numbers**, kept
verbatim. They were run in a single flat environment and therefore contain
**absolute paths** (e.g. `/tmp/denmark/...`) and a few `sys.path.insert(...)`
lines. To run elsewhere, edit the path constants near the top of each script, or
place inputs at the referenced locations. Nothing was rewritten automatically,
so that the release matches exactly what was run.

## Sketches

`sketches/` regenerates the hypothesis pages as SVG. They expect the
**Architects Daughter** font (available from Google Fonts); the scripts reference
it at `/root/.fonts/ArchitectsDaughter-Regular.ttf` — point that constant at your
installed copy. The sketches are illustrative inputs; none of the numerical
results depend on them.

## License and citation

Code is released under the MIT License ([`LICENSE`](LICENSE)). If you use it,
please cite the paper — see [`CITATION.cff`](CITATION.cff). Third-party datasets
(GEUS Jupiter, GERDA, Geoscience Australia gravity) retain their own terms; see
[`DATA.md`](DATA.md).

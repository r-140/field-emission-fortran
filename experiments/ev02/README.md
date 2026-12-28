# EV-02 · Can the two local laws predict the measured tungsten currents?

## Problem statement

[Li et al., Nature Communications (2025), Fig. 2a](https://pmc.ncbi.nlm.nih.gov/articles/PMC12219010/#Fig2)
report emission from a tungsten tip facing a gold plate. The dotted curves
in their figure use corrected effective voltages. Here we use the measured
voltages directly, with no fitted voltage, field or area multiplier.

## Objective

Predict total current at each of the 101 voltage settings for each gap.
Compare elementary FN and cold MG on exactly the same electrostatic field.
Use only the measured series from EV-01. No observations enter calibration.

## Theory and geometry

Use a 4 nm sphere on a cone, total height 400 radii (1.6 µm), as in the
paper's Fig. 2 and Methods. The [supplement, Fig. 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12219010.1/41467_2025_60607_MOESM1_ESM.pdf)
motivates an approximate 135° meridional arc from the pole and a flank
slope dr/d(depth) = 0.22, about 12.4° from the axis. These are estimates
from the drawing. The neck joins the lower hemisphere at a corner.
Use a uniform 4.5 eV work function from the paper's Fig. 3 discussion,
rather than the 4.55 eV polycrystalline default used in MV-01.

The [field solver](../../viz/ev02_field.py) solves Laplace's equation by
a constant-charge boundary element method. The cathode is closed with a
back disk. An opposite image in the infinite grounded anode plane fixes
its potential. A unit potential magnitude on the tip gives the extracting
field magnitude per volt from surface charge divided by vacuum permittivity.
The potential tends to zero at infinity. Each source ring is integrated
azimuthally via a complete elliptic integral and along the panel by
12-point Gauss quadrature with the logarithmic self term subtracted.
Both coordinates and panel lengths are in nm.

The [Fortran integrator](../../src/nanogap.f90) multiplies the field by
the measured bias and converts to V/m. For each law it sums J × 2πr ds
over the exposed sphere and flank. The back disk contributes to electrostatics
only. A density of 1 A/m² over 1 nm² contributes 10⁻⁹ nA.
If any panel reaches barrier suppression the pair is invalid and analysis
stops instead of silently omitting that panel.

## Experimental design and reproduction

Start at the repository root with GNU Fortran, fpm and the EV-01 importer
installed. Run EV-02 directly. It validates data/ev01/points.csv and
reuses it offline. On first use it can copy a valid legacy CSV and
archive from build/ev01 without removing the originals. If the CSV is
missing or invalid, EV-02 invokes the EV-01 importer without plotting.
Only a missing source triggers a download. RAR input needs system libarchive.
To work offline, provide the original data/ev01/li.rar or data/ev01/li.xlsx.
Run once before cleaning an old build to preserve any existing inputs.

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
fpm test
.venv/bin/python -m unittest discover -s test -p 'test_ev02.py' -v
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev02.py
```

The old argument `build/ev01/points.csv` also resolves to the persistent
cache. Other explicit CSV paths are read as supplied. Run
`.venv/bin/python viz/ev01.py` to refresh imported data and EV-01 plots.

The [analysis](../../viz/ev02.py) calls the [fpm example](../../example/ev02.f90)
and writes panels.txt, predictions.txt, comparison.csv, summary.csv and the
two figures under build/ev02. In comparison.csv, signed residuals are
prediction minus observation in nA. Keep the 37 missing currents blank.
Retain negative readings in the graph. Use measured current ≥ 2 nA for
primary scoring, following the reference level of Fig. 2c. Repeat at 10 and
50 nA. These levels are analysis choices, not detector specifications.

## Implementation and checks

[Python tests](../../test/test_ev02.py) check the isolated sphere limit
F/V = 1/R, gap dependence, mesh refinement, sample selection and scoring.
[Fortran tests](../../test/test_ev02.f90) check units, the uniform patch
limit, zero bias, suppression and a local regression. At 5 nm and 20 V
the first fine panel gives 7.78 V/nm and about 674 nA/nm² from MG,
consistent in scale with Supplementary Fig. 3b–c. This is a local check.

## Results

[Full summary by gap and threshold](summary.csv). MAE and RMSE are in nA.
MAPE averages 100 |prediction − observation| / observation. RMS decades
is the square root of the mean squared log₁₀(prediction / observation).
The median ratio below uses the pointwise ratios, not a ratio of averages.

| Gap (nm) | Points ≥ 2 nA | Median FN / measured | Median MG / measured | FN RMS decades | MG RMS decades |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 22 | 129.1 | 14472 | 2.198 | 4.245 |
| 10 | 23 | 190.3 | 23988 | 2.220 | 4.306 |
| 15 | 18 | 125.2 | 15506 | 2.091 | 4.171 |
| 20 | 23 | 99.3 | 12247 | 2.024 | 4.114 |
| 25 | 22 | 118.8 | 14470 | 2.082 | 4.164 |
| 30 | 22 | 181.8 | 22605 | 2.215 | 4.299 |
| 50 | 22 | 86.8 | 10950 | 1.941 | 4.038 |
| 80 | 23 | 83.3 | 10481 | 1.966 | 4.064 |

## Discussion of results

### Reading the I–V curves

![Eight gaps with measured current points and independent FN and MG predictions](iv.png)

Each panel uses the actual voltage range for its gap. The common vertical
axis is linear within ±1 nA and logarithmic beyond. The baseline includes
measurement scatter. At 5 nm and 25.56 V the recorded current is 2.233 nA.
FN predicts about 1,025 nA and MG about 128,793 nA. The model curves rise
too early. The experiment requires a higher voltage for a given current.
The authors' effective-voltage series is excluded throughout.

### Error magnitude and sensitivity

![Median ratio and full observed range at each gap, with unity marked](errors.png)

Each dot gives the median ratio and each segment spans the minimum to
maximum, not a confidence interval. Unity indicates agreement. Both models
overpredict every one of the 175 scored currents. Pooling individual samples
gives median factors of 121 for FN and 14,647 for MG. Raising the floor to
10 nA (109 points) and 50 nA (36 points) reduces these to 88 and 10,481,
then 57 and 6,534. The discrepancy persists across these choices.

## Assumptions and trade-offs

Refining the arc from 64 to 128 panels, the flank from 128 to 256 and the
back from 64 to 128 changes each scored current by less than 0.046% relative
to the fine prediction. This tests discretization at fixed geometry.
It leaves uncertainty in the actual radius, shank and electrode shape.
The calculation assumes full collection and no contact potential, series
loss, heating or space charge. At 4 nm a locally planar barrier may be
inadequate. The experiment alone does not isolate those effects.

## Conclusion

Neither uncorrected prediction reproduces the absolute currents. Elementary
FN is closer here because it predicts lower emission. Its smaller residual
cannot establish that a triangular barrier is more accurate. Test geometry
and curved-barrier sensitivity separately before fitting any correction.

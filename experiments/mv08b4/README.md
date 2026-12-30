# MV-08B.4 · Joint refinement, material sensitivity and Fortran checks

## Question

[MV-08B.3](../mv08b3/README.md) changed the surface mesh and launch count
separately. Its combined repeat also changed six transport controls.
Can the two isolated changes predict a joint refinement at fixed controls?
How sensitive is the Laplace current error to work function and gap?

## Model and experiment

Keep all four emission laws (FN, planar MG, curved MG and energy-resolved
WKB/Kemble, abbreviated ER) and their separate Laplace and stationary
Poisson solutions. The latter close charge, emission and trajectories
independently. The [campaign driver](../../viz/mv08b4.py) adds 52 paired
runs and reads 36 earlier pairs. No previous archive is overwritten.

* High field. Use the same Li-type W tip at 80 nm and 79.28545186 V
  (nominal empty first ring 13 V/nm). Combine 28 matched B.1/B.3 pairs
  with [8 adaptive](gauss/runs.csv) and [4 legacy](legacy/runs.csv) pairs.
  N is 32 or 64 cap panels. G is 6 or 12 trajectories, with another
  adaptive check at 8. Hold the [B.1 base settings](../../viz/mv08b.py)
  fixed, including 12 residence nodes, 0.16 nm launch and 0.12 nm softening.
* Material sweep. Fix N=32 and G=6 with adaptive launch. Calibrate 8 V/nm
  on the empty first ring at each gap, then prescribe that same voltage
  for every material and law at that gap. The biases are 20.58373, 34.36864
  and 48.79105 V at 5, 20 and 80 nm. The eight B.2 reference pairs at
  5 and 80 nm are joined to [24 new pairs](metals/runs.csv) and
  [16 at the intermediate gap](gap20/runs.csv).
* Use the [EV-02 geometry](../ev02/README.md), radius 4 nm and height
  1600 nm. W_Li retains the uniform 4.50 eV assumption. The other
  representative values follow [materials.f90](../../src/materials.f90)
  and [Michaelson (1977), Table III](https://doi.org/10.1063/1.323539).
  The [material decorator](../../viz/mv08b4_materials.py) changes only
  uniform work function on cap and flank. Surface chemistry, crystal
  orientation and a material-specific supply band are outside the model.

## Joint refinement

For each observable write A, B, C, D for (32,6), (64,6), (32,12) and
(64,12). The signed joint change is D/A − 1. The interaction
(D/B)/(C/A) − 1 vanishes if the two individual ratios multiply exactly.
It measures nonseparability, not absolute error.

The [report](../../viz/mv08b4_report.py) checks every edge and the
A→D diagonal. For adaptive launch it also checks both 6→8→12 paths
and the change in N at G=8. The limits are 1% for first-ring field and
5% for total current, collected cap current, effective area and spot RMS.
Missing values cannot pass. The interaction is reported separately.

![Largest field changes and the effect of gap on the ER current error](comparison.png)

| Poisson law | Legacy joint ΔF₁ | Adaptive joint ΔF₁ | Adaptive joint ΔI | Adaptive field interaction |
| --- | ---: | ---: | ---: | ---: |
| FN | −0.032% | +0.011% | +0.044% | −0.009% |
| Planar MG | −1.276% | −0.070% | +0.004% | −0.266% |
| Curved MG | −1.007% | −0.016% | +0.335% | −0.203% |
| ER | −0.903% | −0.012% | +0.366% | −0.185% |

[Joint results](joint.csv) give 40/40 passing adaptive screens and
34/40 legacy screens. The six exceptions are the Poisson first-ring field
and effective area for both MG laws and ER. In particular the legacy ER
diagonal alone looks acceptable, yet one field step reaches 1.619%.
The center of the first panel moves with N. See B.3 for a fixed-arc
comparison. These are finite-grid sensitivity checks.

## Material results

[Excess total ER current](materials.csv), 100 × (Laplace/Poisson − 1),
at nominal 8 V/nm on the tip. Only the cap is traced for collection.

| Uniform work function | 5 nm | 20 nm | 80 nm |
| --- | ---: | ---: | ---: |
| W_Li 4.50 eV | 1.780% | 3.509% | 4.614% |
| W 4.55 eV | 1.490% | 2.940% | 3.865% |
| Mo 4.60 eV | 1.246% | 2.458% | 3.231% |
| Pt 5.65 eV | 0.021% | 0.041% | 0.053% |

At 80 nm, ER Poisson predicts 7.276 µA for W_Li and 0.0541 µA for Pt.
Lower emission accompanies weaker screening in these cases. No threshold
between the three gaps is inferred from the connecting lines.

## Independent numerical checks

The [Fortran 2008 program](../../example/mv08b4_reference.f90) and
[Python driver](../../viz/mv08b4_planar.py) use the same emission
constants and ideal zero-injection planar physics. Fortran bisects the
cathode field ratio using the integrated distance from the first integral
of Poisson, with composite Simpson quadrature after U/V=t⁴. Python solves
the closed current–field relation with Brent's method. For ER, Fortran
integrates the Kemble supply directly over the assumed 10 eV band with
a quadratic energy substitution. Python uses scaled Gaussian quadrature.
The SN factors use angular midpoint and Gauss rules respectively.

* [492 planar pairs](planar.csv) give a largest relative current-density
  disagreement of 1.12e-7 across both branches. The largest absolute
  difference in cathode field ratio is 7.47e-10.
* [144 logarithmic slopes](slopes.csv) use d ln J / d ln V at fixed gap,
  with centered log offsets 0.01 and 0.005 at 4 and 7.5 V/nm. The largest
  relative cross-language difference at the smaller step is 5.84e-9.
* [Planar 5% crossings](thresholds.csv) use FN, planar MG and ER, four
  work functions and gaps 5, 80 and 500 nm. Scan 3–8 V/nm in 0.25 V/nm
  steps, refine sign changes in Python and verify both solutions at the
  root and ±0.05% around it. Twenty cases bracket a crossing. Sixteen
  have no sampled crossing. Planar fields here mean V/d, distinct from
  the nominal first-ring field of the tip.
* [44 cap integrals](cap_check.csv) recompute collected FN and planar MG
  currents in Fortran using the archived Poisson fields and independently
  reconstructed polygonal areas. Maximum relative difference is 2.18e-12.

This validates selected numerical implementations. It does not independently
reconstruct 3D trajectories, the curved barrier or the axisymmetric space
charge. Other tip radii and held-out configurations remain open. No automatic
solver selection is enabled.

## Reproduction

Use the existing project environment or run `bash scripts/experiment.sh setup`.
The default action reads archived CSVs and writes to
`build/mv08b4/archive-report`. Run the following from the repository root.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv08b4
MV08B4_CAMPAIGN=reference bash scripts/experiment.sh mv08b4
MV08B4_CAMPAIGN=all MV08B4_WORKERS=2 bash scripts/experiment.sh mv08b4
```

The reference command rebuilds planar and cap comparisons with gfortran
(or FC) using the saved tip fields. The final command runs all new solves
and requires the B.2 C compiler as well. Individual campaigns are gauss,
legacy, metals, gap20 and planar. The full run uses the earlier archived
pairs as controls. See [tests](../../tests/test_mv08b4.py) and
[summary](summary.json).

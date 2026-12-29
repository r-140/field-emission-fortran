# EV-04C · Validity of the cold Murphy–Good current approximation

## Problem statement

[EV-04B](../ev04/README.md) reduces the planar MG prediction by including the
curved external potential and image energy, but leaves a discrepancy of
several orders of magnitude with Li et al. Some emitting rings have a small
Fermi-level WKB action. Before examining voltage losses in EV-05, quantify
the error due to the two approximations in the cold current law that remained
unchanged in EV-04B: linearization of the action in normal energy, and use of
the leading exponential transmission.

## Objective

Map 1%, 5% and 10% relative errors of the cold analytical current against an
energy-resolved semiclassical integral on the **same barrier**. Separate
the action-linearization and transmission-form effects. Repeat the EV-04B
nanogap comparison at exactly the same geometry and measured crossing
voltages. Do not fit model parameters or reinterpret small discretization
errors as small model errors.

## Short theory

See [energy-resolved cold supply](../../docs/theory/metals/energy-resolved-supply.md).
For the normal energy deficit ε below the Fermi level let
s = dG/dε at ε = 0 > 0. Integrate the zero-temperature free-electron supply
$J=Z\int_0^B\varepsilon D(\varepsilon)d\varepsilon$, where
$Z=a(3b/2)^2$. Recompute the turning points and the WKB action for
the shifted barrier H + ε at each energy. Compare:

| Current law | Energy dependence of G | Probability D |
| --- | --- | --- |
| Analytical MG (EV-04B baseline) | G₀ + sε | exp(−G), infinite band |
| `tangent_exp` | G₀ + sε | exp(−G), finite band |
| `tangent_kemble` | G₀ + sε | 1/(1+exp G), finite band |
| `nonlinear_exp` | Recomputed action | exp(−G), finite band |
| `nonlinear_kemble` | Recomputed action | 1/(1+exp G), finite band |

The last law is the **reference within the stated semiclassical model**,
not the exact transmission for real cathodes. Use
100(J_MG/J_N,K − 1) as the signed current error. Report combined absolute
tolerance intervals, the fixed-action transmission-form error
100(J_N,E/J_N,K − 1) and the fixed-Kemble energy-linearization error
100(J_L,K/J_N,K − 1). The effects can interact and are not additive.

## Experimental design

1. **Planar SN:** 200 matched scaled fields from f = 0.01 to 0.999,
   φ = 4.5 eV (Li et al. W assumption), 4.55 eV (project W), 4.60 eV (Mo),
   5.65 eV (Pt). Refine each scanned transition for the three chosen
   tolerances. The figures give relative errors even in regimes of
   negligible absolute current; log J is retained in the CSV.
2. **Isolated sphere:** radius 2, 4, 8, 16, 50, 100, 1000 nm; local field
   3–10 V/nm in 0.25 V/nm steps, φ = 4.5 eV. Retain the EV-04A nonlinear
   radial potential and spherical image. Recover the planar limit at large R.
   Report every valid row, including errors and a 5% pass/fail label.
3. **Nanogap:** EV-04B `both_anode` barrier, 4 nm W cap, same eight gaps
   (5–80 nm), three measured crossing targets (2, 10, 50 nA), two meshes
   (64 and 128 cap panels). Preserve the planar MG flank as a fixed residual in
   all variants and the EV-04 common domain mask. Require energy-tail resolution
   at every cap panel before scoring a row. Do not rerun or replace EV-04B.
4. **Exact mathematical controls:** inverted parabola and repulsive
   sech² barriers. Check the exact transmission separately from the numerical
   energy integral; check the sech² result against an independently integrated
   normal stationary Schrödinger equation with plane-wave asymptotes.

From the repository root:

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
fpm test
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s test -p 'test_ev0[234]*.py' -v
bash scripts/experiment.sh ev04c
```

The default run integrates the supply in Fortran and compares it against
the Python reference. Off-surface potential, roots and action quadrature
are supplied by Python as in the EV-04 workflow. The explicit compiler-free
reference mode is:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev04c.py --engine reference
```

Outputs are placed in `build/ev04c/`. The full sweep takes longer than the
previous experiment because each panel needs a quadrature over electron
energies in addition to the angular barrier quadrature.

## Implementation

- [Energy-resolved barrier and quadrature](../../viz/ev04c_supply.py):
  extend the EV-03 planar SN quadrature to barrier heights φ + ε; reuse
  EV-04 Fermi-level roots to bracket the expanding forbidden interval,
  regularize both roots with the same sin² mapping and recompute G at each
  energy. Use 32-point energy and 64-point action quadrature, with refinement
  controls at 64 and 128 points (planar angle quadrature 128).
- [Fortran supply integration](../../src/energy_supply.f90): normalize each
  integrand to analytical MG using u = sε, so very small absolute emissions
  do not underflow in the relative comparisons. The [batch
  driver](../../example/ev04c.f90) keeps quadrature data separate from the
  output. The finite-band tangent variants integrate independently of the
  available nonlinear turning-point domain.
- [Comparison and plotting](../../viz/ev04c.py): reuse the original BEM
  potential and image profiles, use the same ring-area quadrature and
  unchanged conical flank current. Map the tolerances, verify batch identity
  and numerical agreement between Python and Fortran, and save explicit
  invalid-domain statuses rather than ambiguous zero currents.
- [Python tests](../../test/test_ev04c.py) and [Fortran tests](../../test/test_energy_supply.f90):
  verify deep-barrier normalization, exact integral for a linear action,
  unchanged MG baseline, analytical planar and spherical limits, independent
  shifted turning points, energy and action quadrature refinement, unresolved
  tail rejection, exact smooth-barrier scattering and targeted BEM profile
  refinement.

## Assumptions and compromises

Cold free-electron supply; an assumed occupied energy span B = 10 eV,
not a fitted or measured tungsten band parameter. Repeat at B = 5 eV on the
planar and sphere grids and in representative nanogap rings. For the main
nanogap sweep hold B at 10 eV. Hold geometry, work function, voltage and the
electrostatic field fixed; retain EV-04B's complete-sphere/plane image
approximation, one-dimensional normal tunnelling and planar flank law.
No temperature, space charge, series resistance or contact potential.

If the energy range is limited by the profile, use an endpoint bound for the
omitted integral under the single-barrier monotone-action assumption. Require
tail/ref ≤ 10⁻⁶; otherwise flag the result as unresolved. This is a bound within
that model, not a bound for unmodeled resonance or scattering mechanisms.
Exclude Fermi-level suppressed barriers; no extrapolation of BEM profiles.
Within the test ranges, the computed target current may be physically very
inaccurate even where the tangent/exponential approximation passes. Thus
the tolerance map is not a universal model-selection rule.

## Results

These are independent Python reference calculations. The Fortran module,
batch executable and test are provided, but fpm/gfortran were unavailable
in the reference environment, so compiling and running them remains open.
All 27 Python EV-02/03/04/04C tests passed (including 9 new tests).

### Planar and spherical accuracy maps

For each material all points from f = 0.01 up to the listed crossing passed
within the scan. Values are local extracting field in V/nm, not voltage
divided by the nanogap distance.

| φ (eV) | Material | 1% upper field | 5% upper field | 10% upper field |
| ---: | --- | ---: | ---: | ---: |
| 4.50 | W (Li) | 0.696 | 4.136 | 8.088 |
| 4.55 | W | 0.707 | 4.202 | 8.235 |
| 4.60 | Mo | 0.719 | 4.268 | 8.383 |
| 5.65 | Pt | 0.975 | 5.733 | 11.679 |

[Planar grid](planar.csv) · [Tolerance interval endpoints](boundaries.csv) ·
[Sphere grid](sphere.csv). All 800 planar and 203 sphere rows are resolved.
Using 5 rather than 10 eV changes the nonlinear Kemble integral by at most
0.635% on the planar grid and 0.00072% on the sphere grid. The maximum
estimated relative unresolved tail on those grids is 1.07×10⁻⁸.

![Relative error maps: cold MG versus the numerical semiclassical reference](validity.png)

At φ = 4.5 eV the following results show the effect even without changing the
geometry or Fermi-level action:

| Local field, V/nm | Planar G₀ | Planar MG error | Sphere R=4 nm G₀ | Curved MG error |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 15.854 | 3.80% | 25.169 | 6.09% |
| 5 | 7.581 | 5.87% | 10.290 | 8.50% |
| 8 | 3.070 | 9.82% | 3.991 | 11.94% |
| 10 | 1.617 | 15.62% | 2.170 | 16.43% |

For the 4 nm sphere, no point in the scanned 3–10 V/nm interval passes 5%.
Already at 3 V/nm, despite G₀ ≈ 25, the energy-linearization error is about
6.09% whereas the transmission-form effect is negligible. The isolated sphere
has a finite potential drop; this conclusion should not be extrapolated to
fields below the scan where a Fermi-level escape path may not exist.

### Nanogap predictions

All 24 points are resolved on both meshes, and the analytical EV-04B
baseline is recovered. On the fine mesh MG overestimates this numerical
energy integral by 11.66–20.25% (median 13.83%); the maximum coarse-to-fine
change of the nonlinear Kemble current is 0.191%. The worst relative tail
bound is below 3.5×10⁻¹³. At the 10 nA crossing:

| Gap, nm | Voltage, V | EV-04B current, nA | EV-04C reference, nA | Reference / target |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 27.4920 | 94,565 | 81,725 | 8,172 |
| 80 | 56.7724 | 49,625 | 43,838 | 4,384 |

Across the 24 fine-mesh points, the median pointwise ratio to the measured
target falls from about 6,505 (EV-04B) to 5,570 (EV-04C). The remaining ratio
ranges from 1,989 to 18,340. None of the 24 points passes 10% for the analytical
MG law relative to the energy-resolved reference.

![Ablations of the energy integral and the remaining nanogap discrepancy](nanogap.png)

[Full nanogap results, including the two meshes](nanogap.csv). In the
5 nm, 10 nA case, keeping the exponential but integrating the nonlinear
action gives 83,928 nA; keeping only the tangent action but using the Kemble
form gives 92,212 nA. The dominant tested correction is the energy dependence
of the action.

### Exact smooth-barrier control

[Transmission controls](smooth-control.csv). At the top of an inverted
parabolic barrier, the exact transmission is 0.5, as in Kemble, whereas the
leading exponential gives 1. In contrast, at the top of a repulsive 1 eV
sech² barrier the exact transmission depends on its width:

| Width parameter, nm | Exact D at the top | Kemble D |
| ---: | ---: | ---: |
| 0.10 | 0.83623 | 0.5 |
| 0.25 | 0.65401 | 0.5 |
| 0.50 | 0.57678 | 0.5 |
| 1.00 | 0.53834 | 0.5 |

The analytical sech² result is independently verified by integration of
the normal stationary Schrödinger equation. This shows why an agreement
threshold against Kemble alone cannot certify true quantum accuracy for
a narrow physical barrier.

## Conclusion

The cold tangent/exponential current is not within 5% of the numerical
energy-integral reference at the EV-04B measured crossing voltages. Even
large Fermi-level action does not guarantee validity of the tangent supply
approximation. Nevertheless, replacing it reduces the median predicted
nanogap current by only about 12% pointwise: the discrepancy of several
orders of magnitude survives. Before attributing the remainder to voltage
loss, retain the exact geometry and this no-fit energy-resolved baseline
as distinct controls. Quantifying errors of WKB itself for the real
metal–vacuum interface, and over-barrier and finite-temperature emission,
remain separate physical validation tasks.

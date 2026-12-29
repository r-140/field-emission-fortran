# EV-04 · Curvature of the tunnelling barrier at the reported tungsten apex

## Problem statement

[EV-02](../ev02/README.md) and [EV-03](../ev03/README.md) show that the
uncorrected planar FN and MG laws substantially overpredict the emission from
Li et al.'s 4 nm tungsten tip. The radius is comparable to the length scale of
the tunnelling barrier. Even though the BEM field already includes emitter
curvature, planar MG assumes a linear potential along the surface normal and
a half-space image interaction. How large is the error from those assumptions?

## Objective

Separate the effect of nonlinear potential variation normal to the surface from
the geometry of the image interaction. Validate both on a fixed-potential
sphere, then compare the four barrier variants at the **reported 4 nm radius**,
the EV-02 electrode voltages and geometry, and the same uniform work function.
No effective field, voltage, area or radius is fitted. The planar MG control is
unchanged.

## Theory

See [the curved-barrier derivation](../../docs/theory/metals/curved-barrier.md).
For the isolated fixed-potential sphere the exact external drop and image
self-energy are

$$
\Delta V(x)=Fx/(1+x/R),\quad U_{\mathrm{im}}(x)=-Q/[x(1+x/(2R))],
$$

where F is in V/nm, x and R in nm, and Q = 0.35999113696 eV nm. Use H = φ − ΔV + U_im
in eV, with φ = 4.5 eV. Numerically integrate the WKB action G and its energy
derivative between two turning points using an angular variable. Define
$t=G'(0)/G'_{\mathrm{tri}}(0)$ and retain the same cold tangent-supply model,
$J=a F_{\mathrm{SI}}^2 \exp(-G)/(\phi t^2)$.

In the nanogap use the BEM potential along each outward cap normal, not the
isolated-sphere external potential. For the image term, a second approximation
includes a plane at the real anode gap using two convergent alternating image
chains for a complete sphere and plane. This is not the exact image Green
function of the sphere-on-cone geometry.

## Experimental design

**EV-04A — isolated sphere.** Radii 2, 4, 8, 16, 50, 100, 1000 and 10⁶ nm
at matched local fields 3, 5, 8 and 10 V/nm. Compare planar MG, nonlinear radial
field only, spherical image only and both. All cases have FR > φ so there is
an allowed far-vacuum region at the Fermi level. Recover planar MG for large R.

**EV-04B — nanogap.** Use the exact EV-02 geometry: R = 4 nm, height = 1600 nm,
spherical arc = 135°, flank slope = 0.22, eight anode gaps from 5 to 80 nm. Use
EV-01's saved first rising crossing voltages at 2, 10 and 50 nA (24 interpolated
sampling locations, as in EV-03). The cap barrier variants are paired at each
ring and use the same local field. For the conical flank keep planar MG; do not
silently discard its small contribution. Output the flank current and fraction.

| Variant | External potential drop | Image interaction |
| --- | --- | --- |
| Planar MG | F x | Planar half-space |
| `field` | BEM along normal | Planar half-space |
| `image` | F x | Fixed-potential sphere |
| `both` | BEM along normal | Fixed-potential sphere |
| `both_anode` | BEM along normal | Complete sphere + infinite plane |

From the repository root:

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
fpm test
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s test -p 'test_ev0[234].py' -v
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev04.py
# Or: bash scripts/experiment.sh ev04
```

The default calls the existing Fortran EV-02 driver for planar controls and
the new Fortran EV-04 driver for the general-barrier integration. To repeat
the checked-in reference without a compiler use:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev04.py --engine reference --output build/ev04-reference
```

For a longer comparison on the EV-02 primary scoring set, pass
`--points data/ev01/points.csv --output build/ev04-raw` (requires the EV-01
cache or original source). This selects the 175 raw measured points at or
above 2 nA; the full raw-data run is not part of this checked-in report.

## Implementation

- [Barrier geometry and roots](../../viz/ev04_barrier.py): analytical sphere
  controls and two image chains (24 images per chain by default), refine the
  maximum, bracket two turning points and map the interval using sin² θ.
  Reject suppressed, unbracketed and disconnected barriers rather than
  returning zero current. Use 64-point Gauss–Legendre angular quadrature.
- [Off-surface potential](../../viz/ev04_potential.py): reuse the original
  EV-02 BEM charge solution; integrate source panels by 16-point Gauss quadrature
  in vacuum using the same single-layer kernel and anode image. The charge
  solution uses the original collocation matrix. Anchor ΔV to zero at the chord
  midpoint using a shape-preserving interpolant through 129 logarithmically
  spaced sample positions from 0.04 nm to min(32 nm, 90% of the ray distance to
  the anode). No potential extrapolation is permitted. For the image calculation
  use nominal sphere radius and the same normal direction; interpolate only the
  smooth additional anode-image term, not the singular spherical image term.
- [WKB action and supply](../../src/curved_barrier.f90): weighted integrals
  of sqrt(H) and 1/sqrt(H) in Fortran. Recompute the prefactor from t, using the
  original FN constants. [Batch driver](../../example/ev04.f90) receives
  the sampled positive barrier heights and Jacobian-weighted quadrature weights.
- [Analysis](../../viz/ev04.py): same cap panels on each model, sum J times ring
  area in log space, add planar flank MG. The default Fortran run checks the
  numerical terms against the Python calculations, and compares its planar
  current with the independently integrated SN reference. Retain the paired
  EV-02 scaled-field mask; record invalid local barriers and do not score them.
- [Python tests](../../test/test_ev04.py) and [Fortran tests](../../test/test_curved_barrier.f90):
  compare against analytic planar roots, planar MG, triangular barrier, isolated
  sphere potential and radial limit; finite-difference the action with respect
  to incident energy deficit; refine angular quadrature, image reflections,
  off-surface source quadrature and interpolant sampling. The new Fortran
  test is automatically discovered by fpm.

## Assumptions and trade-offs

The BEM field is axisymmetric, but a point electron displaced from the axis is
not a ring charge. Use the complete-sphere image model as an approximation at
the spherical cap rather than an incorrect axisymmetric ring image or a
claimed exact cone Green function. The actual cone image and a possible
non-normal minimum-action path are not modeled. No contact potential, series
loss, heating, vacuum space charge, atomic structure or material variation is
included. The correction retains cold free-electron supply and the leading WKB
transmission approximation; it is not the full finite-energy or finite-temperature
integral. As a cautionary diagnostic, report the fraction of corrected cap
current contributed by panels with G < 3. This chosen threshold is not a
rigorous bound on the error of the transmission approximation.

## Results

The following are **independent Python-quadrature reference calculations**.
The Fortran implementation and its tests are supplied but could not be compiled
in the reference environment, which lacks fpm and a Fortran compiler. Seven
new EV-04 Python tests pass; the eleven previous EV-02/EV-03 tests also pass.
All numerical reference data and plots are checked in.

### EV-04A: isolated sphere, R = 4 nm

| Local field (V/nm) | Planar G | Curved field G | Curved image G | Both G | Both / planar J |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 15.854 | 24.643 | 16.159 | 25.169 | 0.00002637 |
| 5 | 7.581 | 10.028 | 7.775 | 10.290 | 0.03493 |
| 8 | 3.070 | 3.840 | 3.197 | 3.991 | 0.27498 |
| 10 | 1.617 | 2.052 | 1.721 | 2.170 | 0.43211 |

[Full radius and field sweep](sphere.csv).

### EV-04B: eight gaps, three current crossings

Medians of **pointwise ratios** for all 24 fine-mesh points, not ratios of means.
RMS log error is sqrt(mean(log10(I_pred/I_meas)^2)).

| Variant | Median I / planar MG | Median I / target | RMS error (decades) |
| --- | ---: | ---: | ---: |
| Planar MG | 1.000 | 18,066 | 4.266 |
| Nonlinear field | 0.4054 | 7,407 | 3.869 |
| Spherical image | 0.8844 | 15,978 | 4.212 |
| Both | 0.3512 | 6,494 | 3.807 |
| Both + anode image | 0.3524 | 6,505 | 3.808 |

All 24 points are valid on both meshes for all four variants. [Complete
comparison including turning points, action, t and residual flank](comparison.csv)
· [Summary grouped by mode and gap](summary.csv). Maximum coarse-to-fine change
relative to fine: 0.013% in peak field and 0.203% in total current. The maximum
planar flank fraction is 0.00655%; with both curved terms and anode image, its
fraction of total current is at most 0.0164%. The small planar flank contribution
is explicitly retained. The targeted finer off-surface quadrature/interpolation
check changes local current densities by less than 0.5%; the isolated sphere
potential recovers the analytical solution to under 0.1% on 256 arc panels.
Adding the anode image to the both-terms variant increases current by at most
0.649% at these crossing points.

## Discussion of results

![Barriers relative to the Fermi level for the isolated control and first nanogap cap panel](barriers.png)

The forbidden interval lies above zero, between two crossings of the Fermi
level. At the isolated 4 nm sphere, F = 5 V/nm, the planar barrier spans
0.08875–0.81125 nm. The corrected barrier spans 0.08745–1.06370 nm. G rises
from 7.581 to 10.290, and t from 1.0561 to 1.4583. The current falls by a factor
of approximately 28.6. Both the smaller tunnelling transmission and the narrower
supply-energy width contribute. At the actual 5 nm gap and 27.492 V, the
corrected first panel barrier is much narrower because its local field is high
(10.69 V/nm). The same radius alone does not determine the size of the correction.

![Convergence of the isolated-sphere current toward planar MG at 5 V/nm](sphere.png)

The vertical line marks 4 nm. The effects converge toward unity as the radius
increases at fixed local field. The nonlinear external potential dominates the
image curvature correction throughout this control at 5 V/nm.

![Current ratios at the 10 nA crossing points and comparison with experiment](nanogap.png)

At the 5 nm gap, 27.492 V, the 10 nA target has planar MG current of 234,608 nA;
using both curvature terms and anode image gives 94,565 nA. At the 80 nm gap,
56.7724 V, the corresponding values are 150,303 nA and 49,625 nA. The corrections
significantly reduce predicted emission but do not come close to accounting for
its absolute discrepancy. Across all 24 points the corrected ratio to target
ranges from about 2,285 to 20,872. The near-overlap of `both` and `both_anode`
curves is expected from the small additional image-plane correction in this
limited model.

Crucially, the high-field case has small G. In the fully corrected variant the
minimum apex action across the selected points is about 0.946 and at some points
about 95.45% of corrected cap current comes from panels with G < 3. The model's
numerical convergence does not resolve its physical accuracy in that regime.
The exact absolute current should not be inferred from this leading-order
WKB/supply approximation alone.

## Conclusion

The dominant tested curvature effect is the nonlinear external potential;
spherical image curvature adds a smaller suppression and the plane image term
adds a small enhancement. For the actual measured crossing voltages, the two
curvature effects reduce MG by about a factor of three, not the four orders of
magnitude needed to explain EV-02. Preserve this as a no-fit control. The full
EV-02 primary raw-data comparison, independent Fortran reproduction, a more
complete curved-cathode image model and near-barrier-top transmission/supply
integration remain validation steps. Voltage loss is a separate EV-05 hypothesis,
not an explanation already established by this experiment.

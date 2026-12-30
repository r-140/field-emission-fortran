# MV-06 · Laplace versus Poisson validity

## Problem statement

A vacuum Laplace solution neglects the charge of emitted electrons.
Even a small change in cathode field can strongly change a tunnelling
current. Comparing Laplace + FN with Poisson + MG would mix this error
with the change in emission law. Determine the electrostatic error
with the law held fixed before testing model cancellation (MV-07).

## Objective

For each law, compare the empty and charged solutions at identical
geometry and voltage. Use Poisson as the reference:
`epsilon_I = |I_L/I_P - 1|` and `epsilon_F = |F_L/F_P - 1|`.
Record 1%, 5% and 10% thresholds independently. For a tip also
record the emission area proxy and radial impact RMS. A current pass
alone is not an optics or field pass.

## Theory

See [Poisson](../../docs/theory/electrostatics/poisson.md) and
[EV-06A](../ev06/README.md). For a cold, planar, one-dimensional diode,
write F_L = V/d, theta = F_P/F_L, J_CL = (4/9) eps0 sqrt(2e/m) V^(3/2)/d².
The exact nonnegative cathode-field branch gives

    j(theta) = J_P/J_CL
             = 3(1-theta)(1+sqrt(1+3 theta))²/[4(2+sqrt(1+3 theta))].

A current tolerance epsilon fixes theta by
log J(theta F_L) - log J(F_L) = -log(1+epsilon).
A field tolerance instead fixes theta = 1/(1+epsilon).
At fixed nominal field, let C = (4/9) eps0 sqrt(2e/m); then

    d_critical = [C F_L^(3/2) j(theta)/J(theta F_L)]².

Use SI here (F in V/m, d in m, J in A/m²), evaluating the expression
in log space. At a fixed F_L in the tested classical branch, gaps
smaller than this threshold pass. At larger d, the same nominal field
requires a larger voltage, but J_CL falls as 1/sqrt(d). Both current and
field errors therefore grow. The crossing calculation uses no
interpolation of the former EV-06A 0.05 V/nm current grid.

The numerical check independently reconstructs dimensionless diode
length from the first integral of Poisson, and evaluates the electron
flight time. Gauss's law gives sheet charge eps0(F_anode-F_cathode),
which must equal J_P times the transit time. This checks classical
transport consistency; it is not an independent Fortran solver.

## Experimental design

**MV-06A (planar):** FN and cold planar MG; effective work functions
from the unchanged [EV-06A table](../ev06/planar.csv):
W_Li 4.50 eV, W 4.55 eV, Mo 4.60 eV, Pt 5.65 eV. These are model
inputs inherited from that experiment, not universal measured constants.
Gaps: 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000 and 10000 nm.
Scan nominal field from 0.25 to 8 V/nm, capped by V ≤ 5000 V and the
common SN barrier domain. Search sign changes on ≤0.05 V/nm intervals
and refine each crossing. Retain all no-crossing intervals and mark
the unexamined upper ranges unsupported. Fields below 0.25 or above
8 V/nm were not examined, and the 5 kV cap is a classical-study
choice, not a sharp relativistic validity boundary.

**MV-06B (axisymmetric pilot):** inherited [EV-02/06D](../ev06d/README.md)
4 nm cap radius, 1600 nm emitter height and uniform 4.50 eV work
function. Gaps 5/80 nm. Nominal first-ring vacuum fields 4/6/8/9 V/nm
choose the voltage on the 32-panel-per-band grid. Same voltage for
both branches and for refined rows (8/9 V/nm); disable contact and
resistance losses for this pilot. Base N=32, 6 launch groups,
12 time nodes, launch/softening 0.16/0.12 nm. Refined N=64,
12 groups, 16 nodes, launch/softening 0.08/0.06 nm. Reduce integrator
step and fixed-point tolerance as well. This is a combined sensitivity
study, not independent convergence of each numerical control.

For comparison only, reuse the EV-06D three-law data and two
convergence-qualified EV-07L heterogeneous energy-resolved cases at
fixed **terminal** voltage with circuit losses. Their vacuum voltages
need not match, so never merge them with the MV-06B fixed-vacuum sweep.

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m unittest discover -s tests -v
bash scripts/experiment.sh mv06
```

The optional worker count is `MV06_WORKERS=2` (default). The native
ring-field evaluator requires a C compiler and is the existing
EV-06D validated backend. Direct Python commands support running
without `--native`; runtime will be longer.

## Implementation

- [Planar continuum driver](../../viz/mv06_planar.py) inverts the
  exact branch and independently checks the threshold using
  [EV-06A scalar root](../../viz/ev06_planar.py), length and sheet charge.
- [Tip driver](../../viz/mv06_tip.py) subclasses the unchanged
  [moving-source solver](../../viz/ev06d_transport.py), adds elementary
  FN on **all exposed rings** and delegates MG to the inherited law.
  Empty gap uses the same BEM, representative cap starts and retraced
  Newton trajectories, with charge zero. Charged gap iterates current,
  positions, residence-time weights and fields self-consistently.
- [Report](../../viz/mv06_report.py) separates paired controls,
  recomputes classifications and revalidates the selected archived
  EV-07L records with their charge, history and launch controls.
- [Tests](../../tests/test_mv06.py) check analytical threshold
  inversion, truncation, conservation, FN units, unchanged MG and
  rejection of inconsistent refinement voltages.

## Assumptions and trade-offs

Cold stationary classical transport, nonrelativistic electrons,
no initial velocity spread, no collisions, no heating, no gate,
no statistical discreteness. All base laws and experiments remain
unchanged. The SN validity mask is applied even to FN for fair
comparison. Planar MG is not assumed to be a validated replacement
for curved or energy-resolved emission on 4 nm tips.

The cap is represented by axisymmetric rings of finite area;
the first ring is not the exact pole. Area is total emitted current
divided by the first-ring density, not an exact pole-area estimate.
Cone currents are included in emitted current; anode RMS and charge
deposition represent cap flux only (uncovered fraction limited
to 0.5%, never inventing cone trajectories). A small mean electron
count is a steady ensemble average, not a resolved particle count.
The refined runs vary several controls simultaneously, so cannot
bound numerical uncertainty independently. No automatic decision
rule or universal current threshold is established.

## Results

### Planar thresholds

10,048 sampled points; 825 interval rows (including unsupported
ranges); 105 threshold crossings. Max absolute direct-root error
6.04e-14, normalized reconstructed width residual 5.56e-16 and
relative Gauss/flight-charge residual 6.67e-16.

| W_Li gap (nm) | MG 5% current threshold (V/nm) | MG 1% field threshold (V/nm) |
|---:|---:|---:|
| 5 | 6.6743 | 7.3372 |
| 100 | 5.6822 | 6.2504 |
| 500 | 5.2675 | 5.7917 |

FN has no 5% current crossing for these examples within their
examined intervals. At 500 nm, its 1% current crossing is 7.5456 V/nm.
The 5 and 10 µm cases have no crossings in their restricted windows
(0.25–1 and 0.25–0.5 V/nm), not proof of validity above 5 kV.
Current error reaches tolerance well before field error in the MG
examples.

![Planar validity thresholds](planar-boundaries.png)

Data: [crossings](planar-crossings.csv), [intervals](planar-intervals.csv),
[checks](planar-validation.csv), [sample grid (gzip)](planar-samples.csv.gz).

### Rounded tip

At base nominal 8 V/nm the current errors for FN/MG are respectively
0.0543%/6.9237% at 5 nm and 0.1367%/16.9544% at 80 nm.
The initial sweep therefore already exhibits different decisions
for the same geometry and specified current tolerance. All 24 requested
paired calculations resolved (16 base, 8 refined). The refined results
at the same base-grid voltages are:

| Gap (nm) | Nominal base field (V/nm) | FN current error | MG current error | MG field error |
|---:|---:|---:|---:|---:|
| 5 | 8 | 0.0611% | 7.7414% | 1.0334% |
| 5 | 9 | 0.1509% | 16.5723% | 2.3055% |
| 80 | 8 | 0.1448% | 17.8930% | 2.0948% |
| 80 | 9 | 0.3600% | 37.6936% | 4.4411% |

Across eight refinement pairs the largest absolute Poisson-current
change is 1.322%. The largest change in the paired MG current error
is 1.878 percentage points. The 5 nm/8 V/nm MG field classification
changes from a 1% pass (0.787%) to a fail (1.033%). Thus a simple
pass/fail near the threshold is not numerically qualified by this
combined refinement. All four selected MG cases fail 5% current
tolerance on both grids; all selected FN cases pass 1% on both grids.
That is an empirical pilot result, not a certified decision bound.

![Rounded-tip current and field error](tip-validity.png)

Data: [paired runs](tip-pairs.csv), [observable-specific flags](tip-validity.csv),
[combined refinement sensitivity](tip-refinement.csv).

### Distinct archive comparisons

EV-06D [matched-terminal rows](archived-axis.csv) retain all three
original laws and distinguish the six independently qualified reference
models from other stationary solutions. The field deficit there is
relative to the empty field at the **Poisson vacuum voltage**, not an
error at equal terminal voltage.

The EV-07L [matched-terminal examples](archived-3d.csv) give:
5 nm pair: current error +5.2603%, radial spot RMS error −0.7187%;
80 nm single patch: +5.0981%, −0.6098%, respectively. The 80 nm
archive has meridian convergence at fixed A=12 only; these retained
comparisons are not new 3D runs or a full angular convergence proof.

## Conclusion

The cold-emission law changes the space-charge threshold. Planar
current boundaries are established within the explicitly examined
classical domain. Rounded-tip results are a paired pilot; the
complete geometry/material map, separately refined numerical
controls, relativistic extension, independent Fortran cross-check,
curved/energy-resolved fixed-vacuum study, gate/array interception
and thermal feedback stay open. MV-07 may use these planar branches
to search compensation roots, without declaring any combined shortcut
valid merely because total current happens to agree.

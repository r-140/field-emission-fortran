# MV series audit after EV-07J

**Scope:** repository review, 29 December 2026. A completed reference
calculation is not a claim of experimental accuracy or a production
Fortran implementation. This audit leaves all existing results intact.

MV means controlled model validity and selection; EV investigates
experimental discrepancies and physical extensions. Use the same
verified implementations and datasets across both tracks, while
keeping the different scientific questions explicit.

| Item | Status | Evidence and remaining work |
|---|---|---|
| MV-01 | Partial | [MV-01.1/02](../mv01.md): W/Mo/Pt, uniform work-function grid, SN mask and selected WKB checks. More material data and grid-wide action tests remain; EV-04C already probes tangent/supply validity. Do not equate equal work functions with equal semiconductor supplies. |
| MV-02 | Complete in stated domain | [MV-02](../mv02.md): 4,400 local-field samples; no eligible pass at 1–50%. Keep as fixed-field control. |
| MV-03 | Complete in stated domain | [MV-03](../mv03.md), [estimator](../../src/mv_slopes.f90), [tests](../../test/test_mv03.f90): slopes, curvature, scaled field, finite windows and masks. Refine threshold boundaries only if needed for a selector. |
| MV-04 | Partial | [MV-04](../mv04/README.md): five matched-field geometries. [EV-02/03](../ev03/README.md) add measured-bias geometry sensitivity. Real 3D finite arrays, dielectric gates and collector losses remain. |
| MV-05 | Complete for original axisymmetric controls | [MV-05](../mv05/README.md); EV-07 maps and optical quadratures are related but surface effective area is not an anode footprint. Extend later to 3D orientation maps and arrays. |
| MV-06 | Partial, broad reuse | [EV-06A](../ev06/README.md) resolved 12,828 planar rows, 471 pass/fail intervals, exact transport and imposed-charge controls; EV-06B/D and EV-07G–J supply stationary transport, charge and footprint diagnostics. Remaining: Fortran reproduction, high-voltage transport domain, independent general geometry/current sweeps (including an actual FN tip law if testing FN), array interception and thermal cases. |
| MV-07/A–D | Open, narrowed | Re-screen existing EV-06A grid first (below), do not re-run it. No near-match detected there. Refine/extend the physical domain before searching all roots/tangencies, interval widths, robustness and cancellation diagnostics. |
| MV-08 | Partial ingredients; integration open | MV-02/03/04/05, EV-04C/06A/06D/07 provide independent observables and model-specific checks, but no unified signed-error/uncertainty/cancellation map. |
| MV-09 | Open | No certified automatic selector. Implement after MV-08, with per-observable error budgets and safe unsupported status. |

## Screening MV-07A with EV-06A data

[Reproduce](../../scripts/mv_audit.py):

```bash
python3 scripts/mv_audit.py
```

[planar-screen.csv](planar-screen.csv) joins FN and MG at exactly matched
material, work function, nominal field, gap and voltage, giving 4,276
matched points (1,069 per W_Li, W, Mo, Pt). Each has four log predictions:
LF, LM, PF, PM. The cancellation diagnostic is

    G = log(J_L,FN) - log(J_P,MG)
      = [log(J_L,FN) - log(J_L,MG)] + [log(J_L,MG) - log(J_P,MG)].

Relative error is abs(expm1(G)), with Poisson + planar MG as the historical
reference. Keep both signed terms and the alternative path through PF.
The best sampled relative error is 98.197% (W_Li), 98.306% (W),
98.403% (Mo), 99.080% (Pt); none of the 4,276 points passes 20%, much
less 1%, 5% or 10%. G is negative at all common samples. These are
grid samples, not a proof of absence of roots or tangencies elsewhere.

The EV-06A [domain table](../ev06/planar-domain.csv) truncates the
1–8 V/nm scan above 5 kV. For 5 µm only the 1 V/nm point remains;
for 10 µm no point is scanned. Do not infer absence of cancellation
in those unsampled regions. Establish an appropriate voltage/energy
domain and validate relativistic transport if needed, rather than
simply extrapolating the classical solver. No new transport solve
is claimed by this audit.

## Revised priorities

1. Preserve MV-01–05 as controls. Close MV-03's stale checkbox.
2. Finish EV-07 source-quadrature/geometry acceptance; distinguish
   solver residuals from convergence and physical validity.
3. Reuse EV-06A to close sampled-domain work of MV-06 and narrow
   MV-07A. Reproduce the Fortran reference; extend the transport domain
   only with an explicit validated model and independent checks.
4. Implement MV-07A–D for new validated domains. Preserve all four
   historical branches, including no-match cases; use the full
   Poisson/curved/energy-resolved references separately where needed.
5. MV-08: hierarchical error maps: elementary FN vs planar MG,
   planar vs curved MG, curved MG vs energy-resolved WKB/Kemble,
   vacuum Laplace vs converged Poisson for the *same* local law,
   and source/launch numerical uncertainty. WKB/Kemble itself is
   a semiclassical reference, not exact scattering or measured truth.
   Distinguish current, slope, emitting-area, field and optical criteria.
6. MV-09: select the simplest validated model *for the requested
   observable and domain*, with separate barrier and vacuum decisions,
   uncertainty, explicit rejection of cancellation-only passes and
   fallback/unsupported status. Report out-of-sample false acceptances.
   Preserve forced models for comparison. Do not designate a universal
   planar-MG+Poisson ground truth in curved or unsupported domains.
7. Extend to gated/finite arrays, thermal feedback and semiconductors
   only after their separate geometrical, thermal and carrier-supply
   validation. Do not reuse metal-specific validity thresholds as
   validated semiconductor transport criteria.

This is a scope and dependency change, not the execution of the
remaining MV-06–09 studies.

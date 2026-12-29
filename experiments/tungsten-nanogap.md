# Tungsten Nanotips Opposite a Gold Plate (planned)

Theory · [How a conductor reshapes the barrier](../docs/theory/metals/schottky-nordheim.md) · [Field enhancement and shape](../docs/theory/electrostatics/rounded-tip.md)

## Problem statement

How does moving the anode change the current for a fixed tungsten tip at the same bias?

## Objective

Compare traces at matched voltages and inspect both current ratios and slope changes.

## Theory

The gap changes the electrostatic boundary conditions. At fixed bias even a modest change in local field can produce a large change in tunnelling current.

## Experimental design

[Uncovering a widely applicable empirical formula for field emission characteristics of metallic nanotips in nanogaps](https://doi.org/10.1038/s41467-025-60607-6) reports bias-dependent measurements on W emitters facing Au, spanning measured tip radii from 2 to 190 nm and gaps from 5 to 100 nm.

For a future comparison, choose traces for a relatively large tip at different gaps to probe anode proximity. Use the actual radius and gap for each trace. Tip curvature and the small gap can affect the tunneling barrier itself, particularly at the smallest radii.

## Implementation

The [single-tip grid](../src/tip_grid.f90) and [normal derivative](../src/normal_field.f90) are starting points. Check mesh clearance at each gap before applying them. The 4 nm benchmark now uses the dedicated sphere-on-cone BEM in [EV-02](ev02/README.md).

## Assumptions and trade-offs

Use only overlapping voltage ranges. Record the radius, gap and uncertainty for each trace before comparing ratios.

## Results

[EV-01](ev01/README.md) reproduces measured curves and the authors’ corrected MG series for a 4 nm tip. [EV-02](ev02/README.md) compares independent FN and MG predictions to the full 4 nm data. [EV-03](ev03/README.md) tests geometry sensitivity at the EV-01 crossing voltages.

## Conclusion

Open question. Can one fixed tip model reproduce both the current ratios and slope changes across gaps?

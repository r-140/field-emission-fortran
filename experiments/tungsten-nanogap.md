# Tungsten Nanotips Opposite a Gold Plate

## Planned comparison

How does moving the anode change the current for a fixed tungsten tip at the same bias? Compare traces at matched voltages and inspect both current ratios and slope changes. The [single-tip grid](../src/tip_grid.f90#L13) and [normal derivative](../src/normal_field.f90#L44) are starting points. Check mesh clearance at each gap before applying them. A dedicated measurement comparison is pending.

## Source and limitations

[Uncovering a widely applicable empirical formula for field emission characteristics of metallic nanotips in nanogaps](https://doi.org/10.1038/s41467-025-60607-6) reports bias-dependent measurements on W emitters facing Au, spanning measured tip radii from 2 to 190 nm and gaps from 5 to 100 nm.

For a future comparison, choose traces for a relatively large tip at different gaps to probe anode proximity. Use the actual radius and gap for each trace. Tip curvature and the small gap can affect the tunneling barrier itself, particularly at the smallest radii. Measurements from this paper are pending import.

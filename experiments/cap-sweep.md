# Rounded-Cap Material Sweep

Use a 10 µm high cone with a 100 nm spherical apex radius and a 15° cone half-angle. Sweep the prescribed apex field from 3 to 5 GV/m for W, Mo, and Pt with illustrative work functions of 4.55, 4.60, and 5.65 eV, respectively.

The Fortran example divides the cap into 8192 midpoint rings. For each ring it samples the surface via `surface_point`, applies the local approximation $F=F_{apex}n_z$, calls the elementary Fowler–Nordheim function and accumulates $J(F,\phi)2\pi r\,ds$. The cone contributes the tangent junction and defines the cap extent. The integral covers the cap. The field is prescribed, so the resulting curves are calculated $I(F_{apex})$ curves.

Primary references for the [emission equation](https://doi.org/10.1098/rspa.1928.0091) and the [near-apex cosine law](https://arxiv.org/abs/1810.11830). The generalized law in the paper applies near the apex. This example approximates its radial dependence with the spherical normal and extends it over the cap. Work-function inputs come from the [materials review](https://doi.org/10.1049/ema3.70019).

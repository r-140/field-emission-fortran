# Notation, constants and units

The outward normal points from metal into vacuum. The electron charge is $-e$ with $e>0$. Use SI throughout action and state-counting integrals unless explicitly converted.

| Symbol | Meaning | Unit |
|---|---|---|
| $w,\Psi$ | Spatial and full wave functions | Normalization dependent |
| $E,E_x,E_F,\mu$ | Total, normal, Fermi energy and chemical potential | J or eV |
| $U,V$ | Electron potential energy and electrostatic potential | J or eV, V respectively |
| $H,\phi,d_F$ | Excess barrier height, work function, energy width | J or eV |
| $\mathbf E,F,\beta$ | Electric field, extracting magnitude, enhancement | V/m, V/m, dimensionless |
| $\mathcal D,G$ | Transmission (also called $T$ in the compact review), action exponent | Dimensionless |
| $T,k_B$ | Temperature and Boltzmann constant | K, J/K |
| $f,v,t$ | Scaled field, action ratio, slope correction | Dimensionless |
| $\mathbf J,J,I$ | Conventional current density, emitted normal magnitude, emitted current magnitude | A/m², A/m², A |
| $m,h,\hbar$ | Electron mass, Planck constant, reduced Planck constant | kg, J s, J s |

## Practical convention

One eV is $1.602176634\times10^{-19}$ J. One V/nm is $10^9$ V/m. Use $k_B\simeq8.61733\times10^{-5}$ eV/K when dividing by a width in eV. Each energy differential in the supply integral also needs conversion.

For $F$ in V/m and $\phi$ in eV use $a=1.541434\times10^{-6}$ A eV/V² and $b=6.830890\times10^9$ V/(m eV$^{3/2}$). For V/nm use $b=6.830890$ in the exponent and multiply the numerical prefactor $a$ by $10^{18}$ for A/m².

In eV and nm the image contribution is $-0.359991/x$ and the field contribution is $-Fx$ for $F$ in V/nm. Then $f=1.439964F/\phi^2$.

[Fortran constants](../../../src/emission.f90) · [Contents](../../theory.md)

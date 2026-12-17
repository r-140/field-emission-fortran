# Spindt field emitter arrays

A Spindt cathode consists of many sharp metal tips on a common conducting base. Each tip sits in a cavity beneath a circular opening in the extraction gate. The gate controls the field at the tip. A separate anode collects electrons that pass through the opening.

![Axial sections of a molybdenum emitter with vacuum or silicon dioxide beneath the gate](figures/spindt.svg)

*Figure 1. The two brown sections belong to one perforated gate. The arrow shows the direction of electron travel along the axis. The dimensions are schematic and the voltages are illustrative.*

## How the gate controls emission

Take the cathode as the zero of potential. A positive gate voltage creates a strong field near the apex because the gate is close to the tip and the apex has a small radius of curvature. The field narrows the surface potential barrier, allowing electrons to tunnel from molybdenum into vacuum. An electron accelerates opposite to the electric field because its charge is negative.

In the elementary Fowler–Nordheim model, the current density at a surface point depends on the local extracting field magnitude $F$ and work function $\phi$.

$$
J(F,\phi)=\frac{A_{\mathrm{FN}}F^2}{\phi}
\exp\left(-\frac{B_{\mathrm{FN}}\phi^{3/2}}{F}\right),
\qquad I_{\mathrm{emit}}=\int_{S_{\mathrm{emit}}}J\,dS .
$$

The exponential makes the current sensitive to small changes in the apex field. Integrate over the emitting surface using the field at each point. Some electrons can hit the gate or the cavity wall, so the anode current can be smaller than the emitted current.

## What the insulator does

In panel C, silicon dioxide electrically isolates the gate from the cathode and supports the gate film. Its thickness helps set the height of the gate relative to the apex. The central cavity remains open to vacuum. Electrons leaving the apex do not tunnel through the oxide.

The oxide also polarizes. To isolate this effect, replace it with vacuum while holding every metal surface and voltage fixed (panel B). The suspended gate is an idealized numerical control. Moving the gate while removing the oxide would mix the effects of geometry and polarization.

## Electrostatic model

Set the cathode and tip to zero potential, the gate to $V_g$ and the anode to $V_a$. Neglecting electron space charge and free bulk charge in the oxide, solve for the potential $\Phi$ in cylindrical coordinates with axial symmetry.

$$
\frac{1}{r}\frac{\partial}{\partial r}
\left(r\varepsilon\frac{\partial\Phi}{\partial r}\right)
+\frac{\partial}{\partial z}
\left(\varepsilon\frac{\partial\Phi}{\partial z}\right)=0,
\qquad \mathbf E=-\nabla\Phi .
$$

Use $\varepsilon=\varepsilon_0$ in vacuum and approximately $3.9\varepsilon_0$ in SiO₂. Within each homogeneous region the equation reduces to Laplace’s equation. At the interface, the potential and tangential electric field are continuous. With the unit normal pointing from oxide into vacuum, the normal displacement satisfies

$$
\mathbf n\cdot(\mathbf D_{\mathrm{vac}}-\mathbf D_{\mathrm{ox}})=\sigma_f,
\qquad \mathbf D=\varepsilon\mathbf E .
$$

For an initially uncharged wall, $\sigma_f=0$. The normal electric field can still jump because the permittivities differ.

## Surface charging and feedback

If electrons strike and remain on the exposed oxide wall, they deposit negative free charge. A simple local model with a leakage time $\tau$ is

$$
\frac{\partial\sigma_f}{\partial t}=-j_{\mathrm{dep}}-\frac{\sigma_f}{\tau}.
$$

Here $j_{\mathrm{dep}}\geq0$ is the magnitude of the deposited electron current per unit wall area. This approximation neglects secondary emission and lateral surface transport. At each step, trace electrons in the current field, update the wall charge, then solve the electrostatic problem again. Both the emission rate and the fraction reaching the anode can change at fixed electrode voltages. If no electrons reach an initially neutral wall, this model predicts no charging.

## From one cell to an array

| Case | Change | Comparison |
| --- | --- | --- |
| A | Start with the tip and anode in vacuum | Establish the apex field and emitted current |
| B | Add the suspended gate | Measure gate control relative to A |
| C | Insert SiO₂ beneath the gate | Isolate polarization relative to B |
| D | Allow charge to accumulate on the oxide wall | Track current drift relative to C |
| E | Repeat the gated cell on a square lattice | Test screening as the pitch changes |

Keep the tip shape, work function, anode position and anode voltage fixed across A–C. Use the same gate voltage sweep in B and C. Check convergence of both the apex field and the integrated current.

For a square array with pitch $p$, the mean emitted current density is $I_{\mathrm{emit}}(p)/p^2$. Reducing the pitch increases the number of tips per unit area but may reduce the field at each tip. A three-dimensional periodic cell can quantify how strongly the gate screens neighboring emitters and whether the mean current density has a maximum within the allowed pitch range.

## References

1. C. A. Spindt et al. (1976). [Physical properties of thin-film field emission cathodes with molybdenum cones](https://ntrs.nasa.gov/citations/19770033755). *Journal of Applied Physics*, 47, 5248–5263.
2. N. Zhu and J. Chen (2017). [Design, Fabrication and Characterization of Molybdenum Field Emitter Arrays (Mo-FEAs)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6190477/). See the discussion of gate height and oxide thickness.

[Return to the textbook](../theory.md)

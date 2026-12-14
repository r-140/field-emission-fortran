# Roadmap

## 0. Documentation

- [x] Define the problem, assumptions, and scope of the first release.
- [x] Describe the structure of the Fortran solver and Python interface.
- [x] Prepare the [theory notes and references](docs/theory.md).

## 1. Planar Metal Emitter

- [ ] Create a Fortran package and CLI using fpm. Add a reproducible example with a specified field and work function.
- [ ] Implement the elementary Fowler–Nordheim equation and compute the logarithm of the current density.
- [ ] Compare the WKB exponent for a triangular barrier with its analytical value. Plot the barrier, J(F), and the Fowler–Nordheim curve.
- [ ] Numerically verify the slope of the Fowler–Nordheim plot and that the current increases monotonically with the field at a fixed work function.

## 2. Tip Geometry

- [ ] Implement a rounded cone with a tangent junction and validate the geometry parameters.
- [ ] Solve the axisymmetric boundary-value problem, extract the normal field at the surface, and integrate the emission current.
- [ ] Verify the field between parallel plates, the scaling of the field with voltage, and sensitivity to the location of the outer boundary.
- [ ] Check convergence of the apex field and total current through three successive mesh refinements. Report both changes and the mesh parameters. For the demonstration case, target a change of at most 1% in the field and 5% in the current between the two finest meshes.

### Tip Emission Experiments

See the [experiment index](experiments/README.md) for reproduction commands, dataset provenance, and source papers.

- [ ] Run the [rounded-cap material sweep](experiments/cap-sweep.md) for W, Mo, and Pt. Integrate the current over the cap in Fortran and plot the results in Python.
- [ ] Reproduce the [Madanat tungsten slope comparison](experiments/tungsten-madanat/README.md) with W1 as the calibration point and W2 as the held-out sample. Report the slope deviation.
- [ ] After solving the electrostatics, digitize the published tungsten I–V curves and compare the slopes and absolute currents. Report sensitivity to the apex radius and work function.
- [ ] After solving Laplace’s equation for a single-crystal tungsten tip, reuse the same surface field to compare emission with a constant work function and with a work function that depends on the local surface orientation relative to the crystal lattice. Compare the surface current density maps, the location of peak emission, and the total currents.
- [ ] Import the [tungsten nanogap](experiments/tungsten-nanogap.md) data and test how changing the anode gap affects the current.
- [ ] Import the [gated molybdenum](experiments/molybdenum-gated.md) data and run the comparison once the geometry includes the extraction gate.

## 3. Visualization and First Experiment

- [ ] Add a Tkinter input form and Matplotlib plots, including an axial cross-section and a map of the field magnitude.
- [ ] Plot the normal field and current density against arc length along the surface. Use a logarithmic scale for current density. Report the apex field and total current.
- [ ] Compare two cone half-angles at the same apex radius, tip height, gap, voltage, and work function. Overlay the field and current density curves and tabulate the total currents and mesh refinement results.

The first release is complete when the experiment can be reproduced from two CLI configurations and viewed in the Python interface.

## 4. Refined Metal Emission Model

- [ ] Add the Schottky–Nordheim barrier and the cold Murphy–Good emission model.
- [ ] Compare the barriers and currents at the same field and work function. For small apex radii, assess how curvature affects the tunneling barrier itself.

## 5. Semiconductors and Nanotubes

- [ ] Start with 6H-SiC. Describe band bending, doping, state occupancy, and electron supply to the surface. Add electrostatics within the material and validate the planar case before modeling a tip.
- [ ] For carbon nanotubes, describe the geometry, electron supply, one-dimensional density of states, and the influence of chirality. Compare with the metal model under the same macroscopic conditions.

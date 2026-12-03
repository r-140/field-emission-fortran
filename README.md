# Field Emission from a Metal Tip

This project aims to reproducibly compare how tip geometry affects the local electric field and emission current. The [project brief](https://chatgpt.com/library?file_id=libfile_e4eac91618708191bd3ef96ec6240d7e&account_id=personal) describes the original problem.

The first release will model an axisymmetric metal tip with a rounded apex facing a planar anode. The inputs are the tip height, apex radius, cone half-angle, tip-to-anode gap, applied voltage, and work function. The model assumes a uniform work function, an equipotential metal surface, and negligible space charge in the vacuum.

The Fortran solver will construct the tip profile and solve Laplace's equation in the vacuum. From that solution it will compute the electric field, the local emission current density, and the total current from the protruding emitter surface. Python will run the solver as a separate process and display the results using Tkinter and Matplotlib. The CLI will also support batch experiments.

## Project Documents

| File | Contents |
| --- | --- |
| [ROADMAP.md](ROADMAP.md) | Milestones, tasks, and acceptance criteria |
| [docs/architecture.md](docs/architecture.md) | Repository layout, boundary-value problem, and data contract |
| [docs/theory.md](docs/theory.md) | The Schrödinger equation, models of metals, derivation of the Fowler–Nordheim exponent, and references |

The repository currently contains documentation. The source layout, CLI, and graphical interface are planned for implementation.

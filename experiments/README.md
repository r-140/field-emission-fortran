# Field Emission Experiments

- [Rounded-cap material sweep](cap-sweep.md)
- [Tungsten slope comparison from Madanat et al.](tungsten-madanat.md)
- [Tungsten nanogap benchmark candidate](tungsten-nanogap.md)
- [Gated molybdenum benchmark candidate](molybdenum-gated.md)

From the repository root, build and run the Fortran example and generate the report. The Python dependencies are listed in the root `requirements.txt`.

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra -J build \
  src/geometry.f90 src/emission.f90 example/cap_sweep.f90 -o build/cap_sweep
./build/cap_sweep > build/cap-sweep.csv
source .venv/bin/activate
python viz/analyze_experiments.py build/cap-sweep.csv
```

The sweep CSV records 41 apex fields per metal. The analyzer writes `build/experiments/slope-comparison.csv` and `build/experiments/experiment-comparison.png`.

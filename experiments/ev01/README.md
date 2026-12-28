# EV-01 · Tungsten nanogap measurements

## Problem statement

Can we reconstruct the measured I–V curves and their Fowler–Nordheim
coordinates from the source tables before using them to test our models?

## Objective

Reproduce the data in [Li et al., Nature Communications (2025), Fig. 2a–b](https://pmc.ncbi.nlm.nih.gov/articles/PMC12219010/#Fig2)
for the 4 nm tungsten apex facing gold. Keep the authors’ effective-voltage
MG series separate from measurements. Check every published FN point
against the corresponding I–V samples.

## Theory

For positive V and I the displayed coordinates are x = 1/V and
y = ln(I_nA) − 2 ln(V), using numerical values in volts and nanoamperes
as in the source workbook. Expressing current in amperes shifts y by
−9 ln(10) ≈ −20.7233, leaving the slope unchanged. These are voltage
and total current coordinates. MV-03 instead uses field and current density.

## Experimental design

[Li et al., DOI 10.1038/s41467-025-60607-6](https://doi.org/10.1038/s41467-025-60607-6)
supply the [original RAR](https://pmc-oa-opendata.s3.amazonaws.com/PMC12219010.1/41467_2025_60607_MOESM3_ESM.rar).
EV-01 reads Sheet1 of `Source Data/Figure 2 a-b.xlsx`. The two plots here
are new renderings from numerical data. The original workbook and article
images stay outside the repository. See the article's [license](https://creativecommons.org/licenses/by-nc-nd/4.0/)
and source notices before reusing the original materials.

From the project root on Linux, use the project environment. Reading RAR
requires the system libarchive shared library (Ubuntu 24.04 package
`libarchive13t64`). Alternatively pass the original extracted XLSX as
the input path to both commands, without opening and resaving it.

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev01/requirements.txt
.venv/bin/python viz/ev01.py
EV01_SOURCE=data/ev01/li.rar .venv/bin/python -m unittest discover -s test -p 'test_ev01.py'
```

The importer stores the archive and points.csv in the Git-ignored
`data/ev01/` directory, which survives `fpm clean`. It reuses a local
li.rar or li.xlsx, then checks build/ev01/li.rar before downloading
the original release. Pass an explicit RAR or XLSX path to import a
local copy. For an XLSX-only installation set EV01_SOURCE=data/ev01/li.xlsx.
Plots and summary.csv stay in build/ev01 unless --output is specified.

## Implementation

The [importer](../../viz/ev01.py) pins SHA-256 digests for the archive
and workbook, checks the gap-dependent headers and sample counts, and
requires finite numbers and increasing voltages. It reads only the named
member in memory. [Tests](../../test/test_ev01.py) cover data integrity,
units, invalid points, alignment, interpolation and the complete release.

In `data/ev01/points.csv`, filter series=measured for Vm and Im.
Series author_MG holds VMG-eff and IMG. Each has its own voltage grid.
The source_row field locates the I–V pair in Excel. The importer keeps
negative currents, records -- as blank and stores both nA and A. It
calculates x and y wherever defined. Published FN columns start at their
own row 2. Each source_x must have a unique match within 5.1 × 10⁻⁶ V⁻¹
and source_y must agree within 6 × 10⁻⁶. These tolerances accommodate
rounding in this release. Only rows with published=True enter the FN plot.

## Assumptions and trade-offs

The [summary](summary.csv) lists the first rising crossing at 2, 10 and
50 nA by linear interpolation between adjacent measured samples. No
smoothing, extrapolation or interpolation across missing values is used.
The extra digits allow reproducibility and do not imply instrument precision.

## Results

Of 808 measured voltage slots, 771 have currents and 37 are missing.
Nine measured currents are negative. There are also 1,107 author-model
samples. All 179 experimental and 467 author-model FN pairs matched.
Maximum absolute differences were 5.002 × 10⁻⁶ V⁻¹ in x and 5.700 × 10⁻⁶
in y. These differences measure reconstruction accuracy only.

## Discussion of results

### How much voltage is needed at a given gap?

![Measured and author-calculated current versus voltage for eight gaps](iv.png)

Read a horizontal line at 10 nA. The solid traces cross it at about
27.49 V for 5 nm and 56.77 V for 80 nm. The required voltage roughly
doubles as the gap grows sixteenfold. For this sharp tip the applied
voltage divided by the gap alone does not determine the current. The
two panels separate the gap groups for readability. Colours identify
gaps. Dotted curves use the authors’ corrected MG voltage axis.

### What changes in FN coordinates?

![Recomputed FN points from the same data within the published windows](fn.png)

Voltage increases to the left. At fixed voltage, a vertical separation
of one unit means a factor of e in current. Compare only common voltage
ranges and check the axis ticks, as the panels cover different intervals.
The nearly straight sections coexist with visible fluctuations, for
example at 15 nm. A fit across a different voltage window can therefore
return a different slope. The authors’ dotted series incorporates a
voltage correction and cannot serve as an independent prediction by our code.

## Conclusion

The source workbook supports reproducible voltage and FN comparisons
at eight gaps. For an independent test, fix the geometry and calibration
on a declared subset, then predict the remaining gaps without refitting.
The 4 nm radius warrants checking curvature corrections before applying
a locally planar emission law.

# Tungsten Micropoints

Theory · [The elementary Fowler–Nordheim equation](../../docs/theory/metals/fowler-nordheim.md) · [Why Murphy–Good changes both factors](../../docs/theory/metals/murphy-good.md)

## Problem statement

Can a model calibrated on one tungsten tip predict the slope magnitude of a second tip from its radius alone?

## Objective

Predict the W2 slope magnitude using only W1 for calibration.

## Theory

If $F_{\rm apex}=kV/R$, the elementary Fowler–Nordheim exponent is proportional to $R/V$ at fixed work function and $k$. The predicted slope ratio is $S_2/S_1=R_2/R_1$.

## Experimental design

[Madanat et al., Jordan Journal of Physics 8(2), 79–85](https://journals.yu.edu.jo/jjp/JJPIssues/Vol8No2pdf2015/2.pdf) measured etched W tips with an anode screen 10 mm away. The [input CSV](data/slopes.csv) transcribes SEM radii from Table 1 and reported slope magnitudes from the captions to Figures 1 and 2. W1 has 145 nm and 12715. W2 has 93 nm and 4839.

## Implementation

The [Python analyzer](../../viz/analyze_experiments.py) reads the [two measurements](data/slopes.csv) independently of the simulated cap currents. Use the [shared plotting command](../README.md#rounded-cap-sweep-and-tungsten-slope-comparison).

## Assumptions and trade-offs

W1 is the calibration point. W2 is the held-out comparison. The prediction tests radius-only scaling under the stated assumptions. Full current validation needs the actual voltage-to-field relation, surface properties and measured I–V points. The radius-derived predictions carry no formal confidence interval because the input CSV contains no reported measurement uncertainties for these values.

The model assumes a common field conversion factor k, equal work functions and a voltage-independent effective area for each tip. Both slopes use the same plotting convention.

## Results

$$
S_{2,\mathrm{pred}}=12715\frac{93}{145}=8155.14,\qquad
100\left(\frac{8155.14}{4839}-1\right)=+68.53\%.
$$

## Conclusion

Here $S$ denotes the magnitude. Radius scaling overpredicts W2. These two observations alone cannot identify which assumption fails.

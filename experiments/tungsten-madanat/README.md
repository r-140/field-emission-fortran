# Tungsten Micropoints

[Madanat et al., Jordan Journal of Physics 8(2), 79–85](https://journals.yu.edu.jo/jjp/JJPIssues/Vol8No2pdf2015/2.pdf) measured etched W tips with an anode screen 10 mm away. The [input CSV](data/slopes.csv) transcribes SEM radii from Table 1 and reported slope magnitudes from the captions to Figures 1 and 2. W1 has 145 nm and 12715. W2 has 93 nm and 4839.

As a preliminary test, assume a shared work function and a common geometric factor in $F_{apex}\propto V/R$. With a constant effective emitting area per tip, the elementary Fowler–Nordheim slope magnitude then scales with $R$. Fit the proportionality to W1 and predict W2. The analyzer uses the paper's slope convention for both samples, so the relative deviation is unaffected by any common axis scaling or logarithm base.

W1 is the calibration point. W2 is the held-out comparison. The prediction tests radius-only scaling under the stated assumptions. Full current validation needs the actual voltage-to-field relation, surface properties and measured I–V points. The radius-derived predictions carry no formal confidence interval because the input CSV contains no reported measurement uncertainties for these values.

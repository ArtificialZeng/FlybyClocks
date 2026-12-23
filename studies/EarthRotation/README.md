# Two Earth rotation projections against a zero-change baseline

[简体中文](README.zh-CN.md) · [Astronomy](../../README.md) · [Inputs](source-excerpts.txt) · [Python](analysis.py) · [Checksums](SHA256SUMS)

**Partial result.** For July 2025 through June 2026, [Malkin’s equation 2](https://doi.org/10.1134/S1063772924700884) had a reported median absolute error of **84.89 ms** for year-over-year changes versus **29.02 ms** for predicting no change. The difference exceeded 25 ms. The other projection remains unresolved.

| Projection | Excess median absolute error over the baseline | Decision |
| --- | ---: | --- |
| Malkin, equation 2 | 55.87 ms | Above 25 ms |
| [Agnew, Fig. 2d](https://doi.org/10.1038/s41586-024-07170-0) | 24.46–31.96 ms under the specified assumptions | Crosses 25 ms |

The test uses 12 comparisons at 00:00 UTC on the first day of each month. The [IERS C04 series](https://datacenter.iers.org/data/254/eopc04_20u24.1962-now.txt) supplies the observations. Agnew’s [published grid](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07170-0/MediaObjects/41586_2024_7170_MOESM2_ESM.csv) and smoothing differ from the requested dates and measurement convention. A source model evaluated at the original dates would address that gap. The analysis script embeds the inputs.

The windows overlap. Neither operational forecasting performance, causation nor future leap-second decisions can be inferred from this comparison.

## Run locally

Run these commands in this directory.

```sh
python3 -m pip install numpy
python3 analysis.py
```

Gemini performed the analysis. Release review covered the files and the scope of the claim. No independent numerical rerun was performed.

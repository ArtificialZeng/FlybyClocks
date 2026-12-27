# How sensitive is the 2024 YR4 lunar exclusion to shared bias?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

In a fixed linear model, a shared 50 milliarcsecond offset moves the target coordinate by at most **2,036.47 km** against a nominal gap of 20,110 km.

The original JWST study already excluded a 2032 lunar impact. This test examines the tolerance of that result to a hypothetical calibration shift shared by all eight February 2026 observations. It uses equal, independent 50 mas coordinate errors for the baseline fit and keeps its weights fixed.

| Quantity on the 2032 Earth B-plane | Value |
| --- | ---: |
| Solution 79, ζ | −280,610 km |
| Nearest endpoint of the lunar interval | −260,500 km |
| Conservative residual clearance | ≥18,073.53 km |
| Reference scale, 1.05 × 720 km | 756 km |
| Minimum clearance in reference units | 23.91 |

A permitted offset reducing the margin to five units or less would refute the claim. The report bounds the sensitivity across linear estimators compatible with the variance budget. The margin is an engineering ratio. It has no probability interpretation. An independent nonlinear orbit fit with correlated measurement errors could test the approximation. This study makes no change to published orbit solutions or impact probabilities.

## Data and verification

[JWST observations of 2024 YR4](https://arxiv.org/abs/2605.20498) · [Orbit solutions 78 and 79, Figure 4 / 轨道更新与图 4](https://arxiv.org/pdf/2605.20498)

[Reported output](reported-output.txt) · [Code listing](audit.py) · [SHA-256](SHA256SUMS)

The script matches the SHA-256 listed in the report and contains the inputs. For an independent check, review it and use an isolated environment with Python 3.9+.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 audit.py
~~~

Gemini supplied the analysis and output. Editorial checks covered provenance and claim scope. The calculations have not been independently rerun.

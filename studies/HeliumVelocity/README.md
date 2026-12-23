# How precisely does the helium line locate the wind on LHS 1140 b?

[简体中文](README.zh-CN.md) · [Astronomy](../../README.md) · [Inputs](he01_raw.txt) · [Python](he01_verify.py) · [Reported output](reported-output.txt) · [Checksums](SHA256SUMS)

**The velocity estimate depends on how neighboring wavelength errors are modeled.** For the 23 September 2024 transit, fixing the published line shape and allowing only a shift gives a best fit of **+1.62 km/s** with correlated noise. Zero bulk shift lies outside the Δχ² ≤ 1 interval, but its Δχ² of **1.85** is below the separate rejection threshold of 4. The published +2.26 km/s also fits this test, with Δχ² = 0.32.

| Spectrum and noise treatment | Best shift, km/s | Width at Δχ² = 1, km/s | Δχ² at zero |
| --- | ---: | ---: | ---: |
| Original mean, correlated noise | +1.617 | **2.321** | 1.85 |
| Mean after the published GP correction, diagonal errors | +2.050 | 0.818 | 59.82 |
| Original mean, diagonal errors | +1.486 | 0.446 | 34.12 |

## What the comparison means

[Cherubim et al., Fig. S5](https://arxiv.org/pdf/2607.14326v1) report a multivariable posterior with a 16th-to-84th percentile width of 0.630 km/s. The primary test required a width of at least 1.260 km/s and Δχ² at zero no greater than 4. The reported interval is +0.450 to +2.771 km/s. With a uniform shift prior from −20 to +20 km/s, the corresponding fixed-template 16th and 84th percentiles are +0.392 and +2.778 km/s.

The original analysis and this one use different parameters and intervals. The published central value remains plausible here. A zero bulk shift can coexist with gas flowing out radially. This exercise cannot decide whether the atmosphere is escaping or which noise model describes the exposures best.

## How to check it

- Use all 129 points of the [released mean spectrum and analysis notebooks](https://doi.org/10.5281/zenodo.20723095) by Cherubim et al. The four arrays and continuum noise settings were transcribed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Wavelength is in vacuum angstroms. Flux, uncertainty and Gaussian process (GP) prediction are in percent. The GP was fitted in the positive absorption convention, so the plotted correction adds the saved GP to flux.
- Calibrate the vector coordinates for the 5,160 K curve in [Fig. 4A](https://arxiv.org/pdf/2607.14326v1#page=12). The same curve appears in panel B. Shift the convolved template over ±20 km/s, with positive velocity indicating redshift. Use the continuum Matérn-3/2 kernel plus the measurement variances for the main test. The two controls change how the flux or uncertainty is treated.
- The reduced χ² of about 0.52 warrants checking the noise scale. The template was selected using these data. The supplied code prints square roots of some χ² differences as sigma values. These conversions have no calibrated detection significance here and are omitted from the [output excerpt](reported-output.txt).

The original team could repeat the test with the full model and joint likelihood. Independent injections into individual exposures with separate wavelength calibration would test whether the intervals have the intended coverage.

## Run locally

Run these commands in this directory.

```sh
python3 -m pip install numpy scipy
python3 he01_verify.py he01_raw.txt
```

Gemini performed the analysis. Release review covered the files and the scope of the claim. No independent numerical rerun was performed.

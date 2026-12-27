# Can changing host weights alone bring the Hubble constant to 67.4?

[English](README.md) · [简体中文](README.zh-CN.md) · [Astronomy index](../../README.md)

**Preliminary sensitivity result.** Keep all 35 supernovae and allow the multiplier on any host galaxy’s original weight to be up to four times that on any other host. Gemini reports a minimum of **69.58 km/s/Mpc** under a fixed calibration. That closes about half of the original gap to [Planck’s flat ΛCDM reference of 67.4](https://arxiv.org/abs/1807.06209).

| Fixed calibration | Reported H₀ (km/s/Mpc) |
| --- | ---: |
| Original weights | 71.8643 |
| Lowest value with a fourfold cap | 69.5810 |
| Highest value with a fourfold cap | 74.3948 |
| Smallest multiplier ratio reaching the reference, 16.6084 | 67.4000 |

## What changes in this test?

[Li et al., Table 3](https://arxiv.org/abs/2504.08921v1) supplies 35 Type Ia supernovae in 30 galaxies with distances from the tip of the red giant branch. A [related study](https://arxiv.org/abs/2612.25044) tests removing influential observations. Here each galaxy keeps a positive weight. The baseline generalized least squares weights account for the shared distance uncertainty of supernovae in the same host. Multiply each host’s contribution by a single factor, renormalize, and keep the distance moduli, standardized magnitudes and Hubble-flow intercept (−3.5798) fixed.

At a chosen target absolute magnitude, split the hosts by which side of that target they fall on. Weighting every host on the lower side as heavily as allowed and every host on the upper side as lightly as allowed gives the smallest weighted residual. The target becomes reachable when that residual first reaches zero. Four hosts carry the largest multipliers at 67.4 — N1316, N4526, N1365 and N4424. Together they contain six supernovae. The fourfold minimum instead puts seven hosts at the cap.

## How far the conclusion travels

The 16.61 factor compares **changes to original weights**, not the final weights themselves. Varying the common zero point by ±0.038 mag and the intercept by ±0.0091 mag on a nine-point grid shifts the required factor from **6.07 to 70.01**. All nine reported fourfold minima remain above 67.4. These scenarios carry no probability weights. This exercise estimates neither the actual selection bias nor the statistical significance of the Hubble tension.

## Evidence and limitations

The [reported output](reported-output.txt) contains the host table and calibration grid. The 35 input rows in the [code transcription](transcription.py.txt) match the frozen research input. The exported listing parses, but its 16,813 bytes differ from the 16,816 bytes reported by Gemini. The cause is unknown. It has not been independently run or authenticated. An independent reconstruction from Table 3 should check the baseline weights and both extrema before using the threshold.

- Reported source SHA-256 `b2f9bcd086059602dec7127fc4181ea87eb5a1537edca8e88abdd458c2f4bc75`
- Exported transcription SHA-256 `6b1d1f33fe24aed38427e1c995452abb5caa6947ca7c03786c4984949f9cd7d3`
- [File checksums](SHA256SUMS) cover only the files archived here.

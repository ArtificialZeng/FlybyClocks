# Can a reference planet hide a CO₂ signal?

[简体中文](README.zh-CN.md) · [Astronomy index](../../README.md) · [Figure data](tr01_raw.txt) · [Python](tr01_verify.py) · [Reported output](reported-output.txt)

One way to remove the imprint of a star is to divide the transit spectrum of one planet by that of another crossing the same star soon afterward. What if both planets absorb light near 4.3 μm? In this simulation, using a hazy model for TRAPPIST-1 b as the reference reduces the CO₂ feature of TRAPPIST-1 e from **60.07 to 38.64 ppm**. A thin nitrogen model leaves **57.04 ppm**.

These are synthetic spectra. This comparison gives no evidence that either planet has an atmosphere. The thermal observations of b [favor a bare surface](https://arxiv.org/abs/2509.02128). The high haze model is a deliberately demanding, finely tuned case.

## What changes when the reference changes?

| Model for b | Signal for e, ppm | Relative sample size | Plot reading range | With calibration uncertainty |
| --- | ---: | ---: | ---: | ---: |
| Flat | 60.07 | 1.00× | Baseline | Baseline |
| 1 bar CO₂ with high haze | 38.64 | **2.42×** | 2.095–2.829× | 2.045–2.893× |
| 0.01 bar N₂ with 1 ppm CO₂ | 57.04 | **1.11×** | 1.025–1.208× | 1.022–1.212× |

The test required a factor of at least two for haze and below two for the thin control. A range crossing two would leave the question open. Both reported ranges stay on the required sides. The displayed endpoints are rounded estimates of model bounds, not confidence intervals.

**How to read 2.42×.** Hold the variance per pair fixed, assume independent measurements and no systematic noise floor, and ask for the same signal-to-noise ratio. The continuous sample size then scales as the inverse square of the signal. This calculation cannot predict telescope hours or rescale a full-spectrum observing program.

## How to check the result

1. Read the green Earth-like curve for e in [Glidden et al., Fig. 2](https://arxiv.org/pdf/2509.05407v1#page=6) and the magenta and yellow-green transmission curves for b in [Gillon et al., Extended Data Fig. 13](https://arxiv.org/pdf/2509.02128v1#page=44). The file contains vector coordinates, ticks and selected raster rows. The modelers' native spectra would provide a better test.
2. Use the two windows from [Allen et al., Appendix A](https://arxiv.org/abs/2512.07695). Shift each curve by a constant so that its mean over 3.7–4.1 μm is 4,800 ppm for e and 7,100 ppm for b. Form the pointwise ratio `7100 × D_e / D_b`. Subtract its mean over 3.7–4.1 μm from its mean over 4.2–4.4 μm. Use uniform wavelength weights.
3. Vary the x and y coordinates of the reference by up to half a pixel and the target depths by up to 0.5 ppm. The expanded range also accounts for color rounding, faint edge pixels, grid alignment and vector tick residuals. The [derivation in Chinese](derivation.zh-CN.txt) treats interpolation between vertices and the shared baseline. See output sections 4–6 for sensitivity checks.
4. Test the assumption with b alone. For the fixed target spectrum and a rectangular absorption band in b, the reported doubling threshold is a **25.80 ppm difference in band means**. A single peak cannot establish this. With a measured reference spectrum, repeat the ratio calculation using the full shape. An independent injection test with native spectra and instrument response could overturn the prediction.

## Run locally

Use Python 3.11 with NumPy 2.x in this directory.

```sh
python3 -m pip install 'numpy>=2,<3'
python3 tr01_verify.py tr01_raw.txt
```

Gemini performed the analysis and supplied the [run log](reported-output.txt). The release review checked the two source PDF hashes, the canonical input, the decoded script hash and Python syntax. The numerical results have no independent replication here. The checks called “independent” in the log are internal cross-checks within the same program. [File checksums](SHA256SUMS) cover the distributed files. The script also hashes just the 92 nonempty, stripped lines between the input markers, joined with LF and no trailing newline.

# Which channel changes the flat-spectrum test for TRAPPIST-1 b?

[中文](README.zh-CN.md) · [Astronomy](../../README.md) · [31 input rows](t8.txt) · [Reported output](reported-output.txt)

**Only omitting the 1.62 µm channel changes the decision at 5%** in a test of the printed Visit 2 spectrum with independent errors. The test rejects a flat line with all 31 channels. With that one channel removed, the observations are compatible with a flat line. This is a post hoc sensitivity check. It cannot determine which points to discard or establish an atmosphere.

**Independent replication pending.** Gemini App supplied the figures below. The exported full script parses, but its SHA-256 differs from the report and it is six bytes shorter. The embedded 907-byte input matches the table transcription. We checked the files and scope without rerunning the statistics.

| Rows used for planet b | χ² / degrees of freedom | Right-tail p | Reported p range under rounding |
|---|---:|---:|---:|
| All 31 | 60.5176 / 30 | 0.000797 | 0.000613–0.001028 |
| Omit row 11, 1.62 µm | 37.6696 / 29 | 0.129860 | 0.114752–0.146149 |
| Omit row 13, 1.75 µm | 54.0895 / 29 | 0.003159 | 0.002534–0.003914 |

Row 13 gives the largest upper endpoint among the other 30 omissions. The [full list](reported-output.txt) uses one-based row numbers and zero-based indices.

## Why this matters

[Peacock, Rustamkulov et al., Eq. 12](https://arxiv.org/pdf/2612.29605v1#page=13) use the spectrum of b as a reference to correct planet h during the same visit. At 1.62 µm the reported depth for b is 6,919 ± 107 parts per million. The paper discusses saturation in this wavelength region. A flagged detector pixel, a point outside the plotted range and a channel excluded from a fit are three different things.

The authors report a reduced χ² of 1.07 for a flat line for b. This particular table-based test gives 2.017 with every row and 1.299 without row 11. Neither matches 1.07. These differences cannot identify the original mask, uncertainty scaling or likelihood. Independent reductions of the same visit and the authors’ unrounded data, channel mask and covariance would resolve the comparison. The [earlier study](../TrappistReference/README.md) used simulated spectra of b and e.

## How to check it

Use the FIREFLy depths and standard errors for b from [Table 8, page 49](https://arxiv.org/pdf/2612.29605v1#page=49). Fit an inverse-variance weighted constant, then refit it after dropping each row in turn. Use the right tail of χ² with one fewer degree of freedom than the number of retained rows. Allow every depth and error to shift independently by up to 0.5 ppm. The hypothesis fails if the full test has p ≥ 0.05 or if the number of single omissions reaching that threshold differs from one. If rounding changes the decision, the result is inconclusive.

[primary.py](primary.py) contains the primary routines and input extracted from the Gemini export. The file runs offline. [transcribe.py](transcribe.py) optionally reconstructs the separate input file. Secondary claims about searching all possible masks are excluded because the supplied search examines restricted sizes and candidate solutions. The paper's original data processing and between-channel correlations are outside this test.

```sh
# Optional input check. Save the linked PDF as h.pdf in this directory.
shasum -a 256 h.pdf
# bf85da4db83e0db2eb5804df543d1f62123028213d19c1a93f24d30b62a39195
pdftotext -layout h.pdf h.txt
python3 transcribe.py
shasum -a 256 t8.txt
# b31df19eec82507473c8b41da38d6827299ba90f5dae69d3e4a6c0a6bd9c6b94

# Reported environment
python3 -m pip install numpy==2.1.3 scipy==1.13.1
python3 primary.py
```

| SHA-256 | |
|---|---|
| Full script in report / 报告所列完整程序 | `2288c691ecaeab7334fe34949cf843f969d813de39810e289890f0ea02963c88` |
| Decoded full script / 解码后完整程序 | `7600ec150bf227622d3e0f8c68e089c7023b821d0f08bcc6f9b512449f1d3e8a` |
| Published excerpt / 公开节选 | [SHA256SUMS](SHA256SUMS) |

# A position test for the candidate 29-day gamma-ray burst lens

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**If future astrometry confines each image to within 10 milliarcseconds of the adopted position relative to the lens mass center, the specified isothermal family falls short of the observed delay.** Gemini reports an upper limit of about 21.39 days, compared with 29.2348 days between GRB 251115A and GRB 251214B.

The condition has yet to be met. The [candidate report, Table 2](https://skydex.org/grb-251115a-251214b-lensed) quotes uncertainties of 365 and 443 milliarcseconds along the two axes of the first image. A position shift large enough to account for the delay is still possible. The [joint analysis](https://github.com/guillochon/grb251115a-251214b/blob/main/paper/main.tex) discusses fits and observational alternatives.

## A test for future images

Use east and north offsets in arcseconds. The proposed mass center coincides with the VLT northeast light peak. Subtracting it gives (−0.075, +0.676) for the November Swift U candidate and (−0.284, −0.474) for the December VLT southwest component. Each relative vector may move anywhere in its own 0.010″ disk.

| Source redshift range | Maximum shear | Reported upper delay at 10 mas |
| --- | ---: | ---: |
| 1.5–3.0 | 0.03 | 21.39 days |
| 1.2–4.0 | 0.03 | 28.87 days |
| 1.5–3.0 | 0.10 | 24.95 days |
| 1.2–4.0 | 0.10 | 33.67 days |

For a single lens plane with a degree-one homogeneous potential, [Witt, Mao and Keeton](https://arxiv.org/abs/astro-ph/0004069) give a delay identity. With convergence κ and a common shear matrix Γ, set A = (1 − κ)I − Γ. The second arrival minus the first equals the time-delay distance divided by twice the speed of light, multiplied by θ₁ᵀAθ₁ − θ₂ᵀAθ₂ with angular vectors in radians. A conservative analytic bound gives 21.47 days after rounding upward in the first row.

All rows use lens redshift 0.635–0.769, convergence −0.05 to 0.10 and flat ΛCDM with H₀ = 67–74 km/s/Mpc and Ωₘ = 0.27–0.33. Allowing both a closer source and stronger shear removes this particular exclusion. A mass center offset or a non-isothermal profile can also matter.

## Where the delay test ends

Within the first row, the delay identity requires a change of at least about **38.86 mas** in one or both relative positions. Holding the second fixed increases the reported minimum for the first to about 66.25 mas. One ellipsoid example near the 38.86 mas limit gives a first-to-second magnification ratio of 0.51. The reported prompt flux ratio is 2.64 ± 0.23. This example reverses the relative brightness. A full lens interpretation still needs to fit the image positions, delay and brightness together.

A different [Chandra protocol](../Chandra33685/README.md) addresses steady X-ray emission. It cannot supply the optical positions required here.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

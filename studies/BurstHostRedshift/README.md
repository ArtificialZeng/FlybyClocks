# Could a host spectrum rule out an isothermal lens for GRB 251115A and GRB 251214B?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**A host redshift of 2 or more could test this model if the two image positions are pinned down first.** Suppose each afterglow lands within 50 milliarcseconds (mas) of its adopted position relative to a fixed lens center. In that case Gemini reports a source redshift ceiling near **1.669** for the lens family below. At redshift 2 or higher, the longest predicted delay is about **25.72 days**. The measured interval is **29.23 days**.

This is a forecast. The [candidate report, Table 2](https://skydex.org/grb-251115a-251214b-lensed) gives uncertainties of 365 and 443 mas along the first position's axes. The two 50 mas disks are hypothetical. The origin of the bursts remains open.

## What observers would need

1. Establish the two afterglow positions relative to the **mass** center. Use the northeast VLT z′ light peak as the assumed center. The adopted east and north offsets in arcseconds are (−0.075, +0.676) and (−0.284, −0.474). Test both disks, including the registration error.
2. Securely associate a spectrum with the background host. A foreground lens redshift answers a different question.
3. Check how tightly independent data constrain the center and the radial profile. A 10 mas shared center offset raises the reported bound to about 1.848. A shift of just 17.05 mas in a favorable direction, or a departure from the isothermal profile, can admit a source at redshift 2.

| Allowed displacement for each image, fixed center | Reported maximum source redshift |
| ---: | ---: |
| 40 mas | 1.516 |
| 50 mas | 1.669 |
| 60 mas | 1.858 |
| 75 mas | 2.243 |

The transition at redshift 2 occurs near 66.22 mas. An [earlier example](../BurstLensJoint/README.md) already matched the delay and brightness order. Here an ellipsoid at source redshift 1.55 fits with displacements below 45 mas and a magnification ratio of 2.64, within the adopted 2.41–2.87 interval. A second example approaches the ceiling. Feasibility alone gives no probability for a common origin.

## How to check the forecast

For a degree-one homogeneous potential on one lens plane with uniform external convergence and shear, the [Witt, Mao and Keeton relation](https://arxiv.org/abs/astro-ph/0004069) reduces the time delay to a difference of quadratic forms. With angles in radians and A = (1 − κ)I − Γ, the model uses

`t₂ − t₁ = DΔt / (2c) × (θ₁ᵀ A θ₁ − θ₂ᵀ A θ₂)`.

DΔt is the time-delay distance and c is the speed of light. Both images must share the same trace-free shear Γ. The script maximizes the difference over the allowed disks and field, then compares it to 2,525,886.467 ± 0.004 seconds. It allows arbitrary angular structure, κ from −0.05 to 0.10, shear amplitude up to 0.03, lens redshift 0.635–0.769 and source redshift 1.5–10. Flat ΛCDM uses H₀ from 67 to 74 km/s/Mpc and Ωₘ from 0.27 to 0.33.

The numbers and certification labels in the output describe Gemini's numerical checks. The public package includes the numerical tables. Two original graphics and an unresolved URL did not survive text export. Restoring whitespace on source lines 615 and 646 recovered the reported digest for all 34,305 bytes.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Install NumPy and SciPy in that environment first. [File checksums](SHA256SUMS) cover this directory.

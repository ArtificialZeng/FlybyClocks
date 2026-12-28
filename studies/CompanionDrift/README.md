# Can calibration drift hide a companion to UCAC2 9255556?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**A constant calibration offset leaves a detectable pattern in the idealized model. A slowly changing offset can erase enough of that pattern to matter.** Gemini reports a signal floor above 0.203° for constant offsets. With linear drift, one constructed example leaves only 0.0973°. That example puts the light at a different point in each color. Whether real stars can reproduce it remains open.

The [orbital analysis](https://doi.org/10.5281/zenodo.25217392) and [interferometry proposal](https://github.com/macrogrants/skydex/blob/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/interferometry-test-and-spm4.md) motivate a search for ordinary stars that might account for an unseen companion's mass. The [earlier test](../CompanionClosure/README.md) used absolute closure phases. Here we ask what a four-hour visit could tell us if the instrument's phase zero point were unknown.

## What survives calibration?

A closure phase combines light measured by three telescopes. The proposed visit samples four telescope triangles at three wavelengths (2.05, 2.20 and 2.35 μm) two hours before transit, at transit and two hours later. That gives 12 series with three values each. In each series we choose the offset or line that makes the largest absolute residual as small as possible. The signal for a given sky configuration is the largest residual left across all 36 values.

| Calibration allowed in each series | Companion light | Gemini's reported result |
| --- | --- | --- |
| Constant offset | Distribution and brightness may differ across wavelengths | Minimum signal between **0.203028° and 0.210546°** |
| Offset and linear drift | One different point per wavelength | One example at **0.097314°** |
| Offset and linear drift | Same distribution and flux ratio across wavelengths | Lower bound **0.120531°**, example at 0.141973° |

For a constant offset the residual is half the range of the three phases. For a line it is one quarter of the absolute difference between the sum of the outer phases and twice the middle phase. A linear trend can absorb much of the change across the visit. The 0.10° threshold is a design goal. No instrument performance or confidence level follows from these numbers.

## Where the example works

The light stays fixed in each channel for four hours. The example centers it 16.5025 milliarcseconds (mas) from the giant at position angle 271.55° east of north. In each channel a point 0.2999 mas from that center supplies all the companion light, 5.9 magnitudes fainter than the giant. The three points differ. The [output](reported-output.txt) gives their coordinates, the fitted lines and all 36 residuals. Real stars emit in all three channels, so their spectra constrain how far the apparent position can shift.

## Scope and next test

- The center spans 8.6–19.6 mas and 260°–277° at epoch 2027.25, combining separate marginal ranges from the [forecast](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/orbit_forecast.json). The giant is unresolved. All companion light lies within a 0.30 mas radius and is 3.7–5.9 magnitudes fainter in total in each channel.
- The model uses the [ESO U1–U4 horizontal coordinates](https://www.eso.org/observing/etc/doc/viscalc/vltistations.html) at declination −52°20′34.8″. Gemini reports a lower bound over 1,724 position boxes for constant offsets. A feasible configuration at 16.6950 mas and 272.50° supplies the upper bound.
- A follow-up can tie all three channels to the same stars using measured spectra. An observing team could inject these signals into real VLTI/GRAVITY calibrator sequences to test drift, noise, bandwidth and averaging. The companion's identity remains unknown.

## Verification status

Gemini supplied the [program](verify.py) and [reported output](reported-output.txt). Run `python3 verify.py` with NumPy installed and assertions enabled. We checked the file digest, syntax and input settings. The calculation uses floating point. Independent execution and external review remain open. [Checksums](SHA256SUMS)

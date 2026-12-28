# Can a group of ordinary stars hide beside UCAC2 9255556?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**The stars' colors change the answer.** An [earlier simulation](../CompanionDrift/README.md) could hide the light by placing it at a different point at each wavelength. When each star has one position and emits in all three channels according to a measured spectrum, Gemini reports a minimum signal between **0.1300° and 0.1432°** in the model. Both ends clear the 0.10° design target.

These are predictions for a proposed observation. The spectra are measurements of other stars. **UCAC2 9255556's companion remains unidentified.**

## How much signal remains after fitting drift?

A [dynamical analysis](https://doi.org/10.5281/zenodo.25217392) raised the possibility that the unseen mass could be a group of ordinary stars. The [interferometry proposal](https://github.com/macrogrants/skydex/blob/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/interferometry-test-and-spm4.md) suggests looking for their light. We ask whether an instrument's changing zero point can mask that light.

A triangle of telescopes measures a closure phase. For each triangle and wavelength, fit a separate straight line to the phases from two hours before transit, at transit and two hours after. Choose the line that minimizes the largest absolute error. The residual size is the absolute second difference divided by four. Take the largest residual across four triangles and three wavelengths, then look for the least visible allowed configuration.

| Model | Result reported by Gemini | Meaning |
| --- | ---: | --- |
| Emission can move freely between wavelengths | 0.097314° | A single example in the earlier study falls below the target. |
| Each position has a mixture of measured stellar spectra | 0.130010° | Reported lower bound for all three giant templates. |
| Same measured spectra, search for a faint signal | 0.143128° | One feasible example sets an upper bound on the minimum. |
| Enlarge the allowed relative color ranges by 25% | 0.115190° | Reported lower bound under this particular stress test. |

The 0.143128° example comes from a local search. The exact minimum remains open. The program uses floating-point arithmetic, a subdivision of the forecast sector, and bounds on each region. It checks that the partition covers its 352 × 272 indexing grid once. This coverage check alone cannot validate the numerical inequalities within each box. The interval carries no statistical confidence level.

## What the model assumes

- Use the [2027.25 forecast](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/orbit_forecast.json) ranges of 8.6–19.6 milliarcseconds (mas) and 260°–277° east of north. The two ranges are marginal. Model an unresolved giant and keep all companion light within 0.30 mas of the companion center for four hours.
- Use [ESO's U1–U4 horizontal coordinates](https://www.eso.org/observing/etc/doc/viscalc/vltistations.html) and monochromatic channels at 2.05, 2.20 and 2.35 μm. The combined light is 3.7–5.9 magnitudes fainter than the giant in each channel.
- Use nonnegative mixtures of 20 K0–M4 dwarf spectra with one of three K giant spectra for the primary. Each contribution keeps its position and 2.20 μm weight. Its flux in the other two channels follows the measured color relative to that giant.

## Data and independent tests

[Rayner et al.](https://arxiv.org/abs/0909.0818) describe the [IRTF spectral library](https://irsa.ipac.caltech.edu/data/IRTF_Extra/SpectralLibrary/overview.html). The frozen [input table](colors.tsv) contains 658 whitespace-separated samples. We retained positive finite wavelengths, fluxes and errors within 0.0025 μm of each channel center. The analysis uses median fluxes. To check extraction, obtain the 23 [listed text files](SPECTRA.sha256) from the [IRTF archive](https://irtf.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/Data/) and run **python3 [extract.py](extract.py) DIRECTORY_OF_SPECTRA** here. The check compares source digests and the reconstructed table byte for byte.

An independent team could repeat the test with a second spectral library and inject synthetic signals into four-hour VLTI/GRAVITY calibrator sequences. Finite bandwidth, actual baseline coordinates, nonlinear drift, noise, stellar motion and spectra outside this library could change the result. The 0.10° threshold has yet to be demonstrated on the target.

## Verification status

Gemini supplied the [program](verify.py) and [reported output](reported-output.txt). Run `python3 verify.py` from this directory with assertions enabled. The reported environment used Python 3.11.8, NumPy 2.1.3 and SciPy 1.13.1. The output excerpt retains the main checks and omits exploratory scans. We checked the file digest, syntax and input settings. The calculation uses floating point. Independent execution and external review remain open. [Checksums](SHA256SUMS)

# Could a compact group of stars hide beside UCAC2 9255556?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**In the model tested here, even the least conspicuous allowed light distribution produces at least one closure phase of about 0.31° or more. Observing only as the star crosses the meridian can miss the signal.** These are predictions for a proposed observation in spring 2027. The companion's identity remains open.

[A dynamical study by Varun Mathur](https://doi.org/10.5281/zenodo.25217392) inferred an unseen companion to this giant. A tight group of ordinary stars is among the alternatives to a single compact object. [James Guillochon proposed infrared interferometry](https://github.com/macrogrants/skydex/blob/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/interferometry-test-and-spm4.md) to look for their light. His forecast supplies the sky region and brightness range for this test. We ask whether spreading the light across several stars could cancel their signal.

## Which observations matter?

A closure phase adds the fringe phases around a triangle of telescopes. A lone point source at the origin gives zero. With four telescopes there are four triangles. At three hour angles and three wavelengths we obtain 36 values. For each allowed configuration the statistic is the largest absolute value among them. We then ask how small this statistic can get.

| Observing design | Radius containing the light | Gemini's reported result |
| --- | ---: | --- |
| Three times, three wavelengths | Point | Minimum between 0.4285° and 0.4317° |
| Three times, three wavelengths | 0.30 mas | **Minimum between 0.3090° and 0.3161°** |
| Three times, three wavelengths | 0.60 mas | Minimum between 0.1742° and 0.1885° |
| Meridian only, three wavelengths | 0.30 mas | One example gives 0.0321° |
| Three times, 2.20 μm only | 0.30 mas | One example gives 0.0819° |

The last two examples fall below the 0.10° design threshold. They show why dropping either two observing times or two spectral channels from this particular setup can matter. Other observing designs remain possible. The 36 values are correlated.

## Assumptions behind the bound

- **Sky position.** At epoch 2027.25, the center lies 8.6–19.6 milliarcseconds (mas) from the giant at position angle 260°–277° east of north. These limits combine separate marginal quantiles in the [orbital forecast](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/orbit_forecast.json). They carry no joint 95% coverage claim.
- **Light.** The giant is unresolved. The companion system is 3.7–5.9 magnitudes fainter. Its light can have any nonnegative distribution inside the stated disk. All baselines in one snapshot share a distribution and contrast. Both can change between times and wavelengths, while the center stays fixed. A constructed example under this freedom need not be a single physical triple following an orbit.
- **Geometry.** Use the [ESO U1–U4 east and north coordinates](https://www.eso.org/observing/etc/doc/viscalc/vltistations.html), ignore height differences, and take the declination as −52°20′34.8″. Observe two hours before transit, at transit and two hours after, each at 2.05, 2.20 and 2.35 μm. Assume monochromatic channels and calibrated phases.

## Reading the numerical evidence

Gemini reports a lower bound of 0.309043° after subdividing the position sector into 464 accepted boxes with none left uncovered. For each box, a signed combination of triangle signals gives a lower bound over the disk. Nonnegative mixtures preserve the linear bound. The code includes a remainder for the nonlinear phase. A separate explicit arrangement at separation 11.2897 mas and position angle 260.9040° yields 0.316042°, an upper bound on the minimum. The interval describes an optimization, with no statistical confidence level attached.

An observing team can inject signals into real VLTI/GRAVITY calibrator sequences and repeat the test with measured baselines, bandwidths, phase drift and noise. The 0.10° threshold is a design choice. The [Gaia BH3 observation](https://arxiv.org/abs/2502.19473) provides an instrument comparison on another target. A null observation alone cannot distinguish a neutron star, a black hole, or faint white dwarfs.

## Verification status

Use Python 3 with assertions enabled and run `python3 verify.py` from this directory. All inputs are in the [script](verify.py). The [reported output](reported-output.txt) comes from the same Gemini conversation. After the client crashed we recovered a text export. It lacked two original graphics and a URL for an internal computation. We checked syntax, the 534-line script against its reported SHA-256, and the input settings against the proposal. The calculation uses floating point with a numerical margin. Independent execution and external review remain open. [Checksums](SHA256SUMS)

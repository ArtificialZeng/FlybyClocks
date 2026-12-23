# How nucleus size changes the recoil budget of 3I/ATLAS

[English](README.md) · [简体中文](README.zh-CN.md) · [Model](verify_3i_atlas_recoil.py) · [Reported output](reported-output.txt)

**At a radius of 1.30 km, the two gases fall short on all four dates in both orbit fits. At 1.10 km, none of the eight comparisons shows a shortfall.** The comparison holds density at 500 kg/m³ and gas speed at 600 m/s. For a sphere, mass scales with the cube of the radius. A smaller nucleus accelerates more under the same thrust.

The [Hubble estimate](https://arxiv.org/abs/2601.21569) assumes a geometric albedo of 0.04. A [JWST thermal model](https://doi.org/10.1093/mnras/stag2142) gives a nominal **diameter** of 2.2 km at a beaming parameter of 1. These are two model choices. The second leaves room for the required recoil in an ideal limit. Whether actual jets achieve it remains open.

## Four dates in November 2025

The three acceleration columns use 10⁻⁸ au/day². Compare the required minimum with the ceiling for each radius. The last column gives the minimum fraction of the assumed upper water production that would have to contribute directly and in the same direction at 1.10 km, with all the CO₂ already contributing.

| Date UT | Fit | Required | Ceiling at 1.30 km | Ceiling at 1.10 km | Water at 1.10 km |
|---|---|---:|---:|---:|---:|
| 11-02.25 | JPL54 | 2.6655 | 2.3346 | 3.8537 | 61.5% |
| 11-02.25 | ng2 | 2.8352 | 2.3346 | 3.8537 | 67.0% |
| 11-12.30 | JPL54 | 2.7068 | 2.0193 | 3.3332 | 76.2% |
| 11-12.30 | ng2 | 2.7655 | 2.0193 | 3.3332 | 78.5% |
| 11-19.30 | JPL54 | 2.4502 | 1.6011 | 2.6428 | **90.2%** |
| 11-19.30 | ng2 | 2.4847 | 1.6011 | 2.6428 | **91.9%** |
| 11-25.63 | JPL54 | 2.1517 | 1.5220 | 2.5123 | 82.7% |
| 11-25.63 | ng2 | 2.1723 | 1.5220 | 2.5123 | 83.7% |

On November 19 the smaller nucleus still needs **90.2% to 91.9%** of that upper water budget. Water released from detached ice grains can appear in a gas measurement without exerting that recoil on the nucleus. This fraction is a requirement of the model. The spectra do not supply a measurement of it here.

## What the comparison tests

1. Take the [JUICE/MAJIS production rates in Table 1](https://arxiv.org/abs/2607.08603). Add twice the listed error to each rate. Multiply the combined mass flow of H₂O and CO₂ by 600 m/s and divide by the spherical mass. This gives the ceiling for perfectly aligned flow directly from the nucleus at that speed.
2. Use [the JPL54 and ng2 coefficients in Table 1](https://arxiv.org/abs/2610.38485). Vary each component and the time lag separately by up to twice its quoted error. The smallest component magnitudes give the smallest vector norm. Divide it by the largest squared heliocentric distance in au over the allowed lag times. In the two-body model the hyperbola has a single radial minimum at perihelion, so the maximum distance is at an endpoint.
3. Use the [archived JPL orbit](https://www.johnstonsarchive.net/astro/3I_atlas.html) and [Spada et al. Table A.1](https://arxiv.org/pdf/2603.00782#page=12) separately. The test requires both fits to exceed the ceiling on at least one common date. The fits share observations. The parameter box has no assigned joint confidence level.

## Evidence and limits

Gemini supplied the analysis, code and reported values. This release did not independently rerun the calculation. Run `python3 verify_3i_atlas_recoil.py` offline with Python 3. The inputs are embedded. Sections 2 and 4 print the comparisons and thresholds. The two speed thresholds in section 4 hold production fixed or assume it scales with speed, respectively.

The model uses approximate epochs and two-body distances. Section 3 explores assumed perturbations and distance margins. Its bounds have no independent validation here. No full orbit integration or Horizons comparison is included. Fitted accelerations are model estimates. Gas speed, aperture, sampling time, collimation, other species and dust can all change the budget. This test cannot establish an anomalous force or rule out natural outgassing.

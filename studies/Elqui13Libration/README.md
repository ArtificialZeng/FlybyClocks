# Does ELQUI13 travel with Jupiter?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**If the 42 archival positions belong to one body, the reported simulations put it in Jupiter’s leading Trojan cloud.** The candidate's orbit would rock back and forth around a point 60° ahead of Jupiter. The simulated pattern persists across 5,000 years backward and 5,000 years forward from April 2025.

**Provisional result.** The orbit is a proposed linkage from [Joshua Aurich and Keystone Intelligence](https://www.keystoneintelligence.ai/research/asteroid-linkages). ELQUI13 is their working label. This study makes no discovery or naming claim. The exported script also differs from the original digest, as detailed below.

## What makes the orbit interesting?

A similar orbital period alone cannot identify a Trojan. A body can drift past Jupiter in longitude even when their orbital periods are close. A Trojan repeatedly reverses direction relative to Jupiter. For a leading Trojan, the difference in mean longitudes oscillates around +60°, near the L4 point.

Gemini used the fitted state and twelve variants, one in each direction along each of the six principal axes of the published covariance matrix at three standard deviations. The table gives the range over the 13 sampled trajectories. A cycle requires a return crossing of the band from 59° to 61°.

| Time from the reference epoch | Range of angle across 13 paths | Cycles per path | Approximate period |
| --- | ---: | ---: | ---: |
| 5,000 years into the past | 46.63° to 76.28° | 33 | 151.6 years |
| 5,000 years into the future | 46.68° to 76.38° | 33 | 151.0 years |

The required minimum was ten cycles in each half, with the angle remaining between 0° and 180°. The main calculation includes the Sun and four giant planets with a massless candidate. The report gives quarterly samples, a step-size check and a separate calculation that includes inner planets for the nominal orbit. See the [reported rows](reported-output.txt).

## Which evidence could overturn it?

- **The linkage.** All variants inherit the same association of archival observations. A misidentified track can invalidate the fit, even if the variants agree perfectly. They sample twelve directions without covering the full uncertainty region.
- **The dynamics.** Repeat the integrations with a separate solver and independently refit the astrometry. A trajectory crossing 0° or 180° would fail this test. The time span cannot establish permanent stability. [Greenstreet and colleagues](https://arxiv.org/abs/2309.06609) discuss temporary companions of Jupiter.
- **New positions.** Compare observations to the [original two-night predictions](https://skydex.org/keystone-decam-four) before refitting. The proposed windows are 03:50–04:50 UTC on May 4 and 03:40–04:40 UTC on May 7, 2027, at Cerro Tololo. A successful recovery would test the linkage. The new orbit would still need a resonance test.

## Data and export discrepancy

Use `outer/archival-checks/orbits/states.json` in the [original supplement](https://www.keystoneintelligence.ai/research/asteroid-linkages/supplement.zip), solution `fit_ELQUI13`, epoch MJD 60790.0 TDB. Planetary barycenters are relative to the Sun at the same epoch in the equatorial frame, from JPL DE421. The code embeds the initial conditions.

| Source | Bytes | SHA-256 |
| --- | ---: | --- |
| Gemini's declared source | 25,785 | `937aaf7b86c72dbba235a342d9586b91e679216d3e039f735ec14928d49d05cb` |
| Decoded export supplied here | 25,773 | `dc04da8e964893b62953e79b1d1c1cba51b0cd79aa4b43cb5b35df39f571f954` |

We could not localize the difference. The reported numbers need verification against a separate implementation before scientific use.

## Verification status

Gemini supplied the [exported script](verify.py) and [reported output](reported-output.txt). We checked the embedded state, covariance, planetary vectors and syntax. **The export does not match the reported digest.** For an independent test, use Python 3.11 and NumPy, then run `python3 verify.py`. The [checksums](SHA256SUMS) identify the files here. Independent execution and review are pending.

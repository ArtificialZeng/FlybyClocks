# Can six nights pin down the orbit of ELQUI13?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**The fit favors motion ahead of Jupiter. Whether another orbit can fit the same observations and cross to the other side remains open.** Gemini reported that all four starting guesses led to the same fit. A trial orbit that did cross missed the measured positions by far more than the allowed error.

ELQUI13 is a candidate linkage proposed by [Joshua Aurich and Keystone Intelligence](https://www.keystoneintelligence.ai/research/asteroid-linkages). The [earlier study](../Elqui13Libration/README.md) asked how a solution using 42 positions moves over time. Here the fit uses just 17 positions from six nights at Cerro Tololo between March 26 and April 28, 2025. The multiyear state supplied one initial guess. Three others came from trial distances. All interpretations assume that the 17 detections are of the same object.

## Two conditions that must hold together

1. **Fit the observations.** The weighted sum of squared residuals (χ²) must be within 12.592 of the minimum. The root mean square of the angular distances from the observations must be at most 0.12 arcseconds.
2. **Cross to the other side.** Start in the leading half of Jupiter's orbit. Over 500 years in either direction, the difference in mean longitude between the candidate and Jupiter must enter the interval from 185° to 355°. This allows a 5° margin.

| Reported example | χ² | Radial RMS in arcseconds | Range of angle, 2-day step | Crosses? |
| --- | ---: | ---: | --- | --- |
| Best fit found | 10.9823 | 0.0632 | 46.83° to 76.26° | No |
| Fit near the threshold (B1) | 23.5743 | 0.0914 | 46.58° to 76.61° | No |
| Trial crossing orbit (B2) | 42,686.59 | 3.9778 | 24.66° to 335.67° | Yes |

The [reported output](reported-output.txt) includes the states, all 17 residual pairs and a second run with a four-day step. The propagation uses the Sun and four giant planets. The separate eight-planet result in section 6 of the output concerns the fit at the reference epoch.

## Why the question remains open

The search covered trial ellipses with semimajor axis 2–10 au, eccentricity below 0.7, perihelion beyond 1.3 au and prograde inclination below 60°. The original report labels the alternative **REFUTED**. Our decision is **UNRESOLVED** under the rule set before the search. Failure to find a passing orbit only settles the question if every allowed orbit is excluded.

- `scanFrozenDomain` uses differences between adjacent grid samples to estimate how fast the error changes. An estimate at those samples cannot bound variation everywhere between them.
- `prop4g500yr` uses opposite displacements along six directions. The script supplies no bound on combinations of those displacements or higher-order errors throughout the allowed region.
- The script tries a short list of target semimajor axes for B2. It does not show that B2 is the crossing orbit with the smallest possible residual. Its final verdict is printed unconditionally.

## What another team can check

The [source archive](https://www.keystoneintelligence.ai/research/asteroid-linkages/supplement.zip) contains `common/orbit_residuals.csv` and `outer/archival-checks/orbits/states.json`. The script embeds the 17 observations, station positions, JPL DE421 vectors and reference state at MJD 60790.0 TDB. A qualifying trajectory would settle the existence question. Exclusion needs a bound over the full continuous domain.

For the separate question of whether the detections belong together, compare the predictions for 2007, 2015 and 2022 with archival images. Section 8 also gives forecasts for May 4 and 7, 2027, for comparison with the [proposed recovery visits](https://skydex.org/keystone-decam-four). These are modeled positions. A recovery would help test the linkage without proving uniqueness from the six nights alone.

## Verification status

Gemini supplied the [original script](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. Use Python 3.11 with NumPy 2.1.3 and SciPy 1.13.1 as reported. Run `python3 verify.py` in this directory. The script prints a fixed verdict regardless of its numerical output. [File checksums](SHA256SUMS) cover this directory.

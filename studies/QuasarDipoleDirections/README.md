# Do the two quasar catalogues point in the same direction?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

Subtract the expected signal from our motion and the two baseline quasar dipoles point **151.58° apart**. Gemini reports that fitting both residuals with one common direction requires changing at least one central vector by **0.01002** in dimensionless dipole units.

## What a common direction requires

Use the maximum-likelihood central estimates for Quaia G20.0 and CatWISE in [Tables 1–3 of the catalogue study](https://arxiv.org/abs/2612.35505v1). Subtract vectors of length 0.0053 and 0.0072 respectively toward Galactic longitude 264.0° and latitude 48.3°. Let the catalogues respond with different, nonnegative amplitudes along a single unit vector. Minimize the larger of the two Euclidean corrections.

| Choice | Reported correction |
|---|---:|
| Same direction, baseline estimates | 0.01002247 |
| Lower bound allowing half a last digit of rounding | 0.00995969 |
| Same direction, alternative ABC estimates | 0.006857 |
| Opposite signs allowed, baseline estimates | 0.002603 |

The last row changes the physical assumption. An unoriented line can fit vectors that point in opposite directions. With nonnegative amplitudes, the optimal baseline direction is near (260.77°, 41.53°) and the two fitted amplitudes are 0.005136 and 0.000225.

## What would change the interpretation

The preset tolerance of 0.005 is a geometric threshold. Printed-digit rounding captures very little of the measurement uncertainty. For example, varying only the two ABC amplitudes over their quoted ranges can lower the reported correction to 0.003018. A significance claim would need joint simulations of the survey masks, catalogue overlap and measurement uncertainties. This calculation cannot establish cosmic anisotropy.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

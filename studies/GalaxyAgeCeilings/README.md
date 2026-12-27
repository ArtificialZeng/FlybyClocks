# Which JWST galaxy looks too old? It depends on the fit

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**Two fits flag different galaxies.** For the 21 objects in [Appendix A, Table 1](https://arxiv.org/abs/2612.18530v1), Gemini reports that each fit places the lower end of one age interval above a deliberately generous cosmic age ceiling. No object crosses it under both fits.

| Object | Redshift used | Ceiling | CIGALE lower age | [L26](https://arxiv.org/abs/2601.16772) lower age |
| --- | ---: | ---: | ---: | ---: |
| J-0211388 | 8.38 | 1.604 | **1.862** | 0.005 |
| J-1050323 | 6.85 | 2.096 | 0.380 | **3.890** |

Ages are in billions of years. The two age columns are the published 95% lower endpoints for the oldest stellar component. For a photometric redshift we used its lower endpoint, which makes more cosmic time available. A bold value exceeds the ceiling.

## How the ceiling works

In an expanding spatially flat universe governed by general relativity, assume conserved nonrelativistic baryons and nonnegative energy density in all other components. Retaining only the baryon contribution in the expansion rate gives an upper bound on elapsed time. For a physical baryon density floor `ω_b = 0.020` and no formation delay, the bound in Gyr is `6.518615 / (sqrt(ω_b) × (1+z)^1.5)`. This idealized stress test extends the assumed density floor back to the start of the expansion.

At floors 0.018 and 0.0224 the same two objects are flagged separately. Independent half-digit rounding changes also leave the primary classification intact. For comparison, applying a more restrictive matter floor of 0.143 flags C-14924 in both columns. The choice of ceiling matters. These counts cannot be compared directly with the original paper’s six flags under its standard cosmology.

## What an independent observation could settle

The two fits share photometry, so their probabilities should not be multiplied. A [previous analysis of J-1050323](https://certxiv.org/abs/certxiv%3A2612.00019) already investigated a baryon ceiling for that object. The comparison here pairs two columns for all 21 objects. Independent work on [JADES-211388, Appendix C.3](https://arxiv.org/abs/2401.08782) discusses young stars and obscured nuclear emission. None of these interval comparisons establishes stars older than the Universe.

A useful check would fit both objects without a cosmological age cutoff and with alternative dust, gas and nuclear emission models. At the same redshifts the flagged lower endpoints would need to fall by about 0.258 Gyr for J-0211388 and 1.795 Gyr for J-1050323 to reach their respective ceilings. Spectroscopic confirmation of the latter’s redshift is especially relevant. The attached program works from the published table and performs no new spectral fit.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

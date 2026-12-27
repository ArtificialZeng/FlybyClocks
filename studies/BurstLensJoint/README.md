# A lens can reproduce both the 29-day delay and the brightness order

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**A counterexample rules out our proposed 100 milliarcsecond exclusion.** For the candidate pair GRB 251115A and GRB 251214B, Gemini found an ellipsoidal lens with a common source, two images, a delay of 2,525,886.467 seconds and a first-to-second magnification ratio of 2.6391. Both model images are within 66 mas of the adopted positions. This demonstrates feasibility. Whether the bursts came from the same event remains open.

## A model another team can test

Take east and north offsets in arcseconds from the northeast VLT light peak. In the [candidate report, Table 2](https://skydex.org/grb-251115a-251214b-lensed) the adopted offsets are (−0.075, +0.676) and (−0.284, −0.474). The first position has uncertainties of 365 and 443 mas along its axes. The two 100 mas disks are a test condition. The measured prompt ratio 2.64 ± 0.23 is used as the design interval [2.41, 2.87].

| Quantity in example W1 | First arrival | Second arrival |
| --- | ---: | ---: |
| East, north in arcseconds | −0.081524, +0.740817 | −0.241143, −0.425040 |
| Shift from adopted position | 65.14 mas | 65.07 mas |
| Signed magnification | +5.6624 | −2.1456 |
| Stationary point | Minimum | Saddle |

In principal axes the singular isothermal ellipsoid has convergence b / (2√(q²x′² + y′²)). Take q = 0.76, b = 0.5616″ and angle 0.78 radians from east. Add external convergence −0.01 and shear components (0.0122, 0.0087). The common source lies at (0.0385, 0.1196). Lens and source redshifts are 0.735 and 1.52. Flat ΛCDM with Ωₘ = 0.30 and H₀ = 70.2348772 km/s/Mpc fits the delay within 0.004 seconds. H₀ was adjusted to fit the delay. This exercise cannot measure it independently. Use the full precision in the [output](reported-output.txt) for any comparison.

## What changes from the earlier test?

[Prior lens modeling](https://github.com/macrogrants/skydex/blob/main/findings/followups/grb-251115a-251214b-lensed/sonnenfeld-lens-models2.md) allowed wider motion of the first image. Our [earlier timing test](../BurstLensGeometry/README.md) required about 38.86 mas of motion in at least one position. One trial lens there predicted the wrong brightness order. A different near-boundary lens, W3, gives the right order with a ratio of 2.682 at a common allowed radius of 38.8593 mas. A third example, W2, works even without external convergence or shear.

The near-boundary solution depends on extreme choices in the permitted ranges, including source redshift 1.5, lens redshift 0.769 and external convergence −0.05. We retain only the approximate radius. The reported numerical bounds are extremely close at their endpoints. Astrometry, the mass center, redshifts, departures from isothermality or differential magnification could change the interpretation. Independent image reconstruction remains important.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Install NumPy in that environment first. [File checksums](SHA256SUMS) cover this directory.

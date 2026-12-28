# How much did image A of AT 2026anfn fade?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**The primary measurement requires a loss of at least 13% of the light from the original region under the assumptions below. A wider Hubble aperture admits a solution with no loss.** This sensitivity matters because Hubble and Webb used different filters to observe the same lensed image.

The [Skydex discovery and follow-ups](https://skydex.org/macs0416-system6) already reported the brightness change in MACS J0416 System 6. We ask whether the filter change could account for it even if a static lens magnifies some parts of the source far more than others. The test uses image A alone. It needs neither a time delay nor a magnification ratio between images A and B.

## Where the inference holds

| Hubble aperture | Assumed fractional error floors for Hubble and Webb | Webb reductions requiring a loss |
| --- | --- | ---: |
| 0.15″ | 12% and 7% | 8 of 8 |
| 0.26″ | 12% and 7% | 0 of 8 |
| 0.39″ | 12% and 7% | 0 of 8 |
| All three | 20% and 20% | 0 of 24 |

These reductions reuse the same exposures. The counts measure sensitivity to choices in the analysis. The primary pair uses the 0.15″ Hubble aperture and the Webb `i2d/base` aperture of 0.115″.

| Image A | Band | Flux density in nJy | Interval in nJy |
| --- | --- | ---: | ---: |
| Hubble, September 2, 2025 | F140W | 151.61 | 100.34–202.87 |
| Webb, January 10, 2026 | F150W | 61.77 | 47.11–76.44 |

Each interval extends two combined errors either side of the measured flux. The script adds the larger reported scatter and the fractional floor in quadrature. The two intervals carry no joint confidence claim.

## Why the spatial pattern of a static lens drops out

Let **K** be the largest early F140W to F150W flux density ratio allowed by the model. If every component satisfies F140W ≤ K × F150W, summing components with nonnegative weights preserves that relation. Multiplying each patch by its local magnification and integrating preserves it too. This assumes the magnification at each location is independent of wavelength and unchanged between visits.

Gemini reports **K ≈ 1.14184**. If the original region kept all its F150W light, the late total would include at least that much light, even if the source expanded. The most early F140W light this allows is then **1.14184 × 76.44 ≈ 87.28 nJy**, below the primary lower limit of **100.34 nJy**. The minimum loss fraction follows from `1 − K × late upper limit / early lower limit`. It applies to the magnified, attenuated F150W flux at fixed projected positions. The early F150W value is inferred from the spectrum.

At 0.26″ the early lower limit drops to 85.88 nJy. A 50,000 K spectrum with no extinction can have 87.28 nJy in F140W and a constant 76.44 nJy in F150W. Section 5 of the [output](reported-output.txt) also gives a counterexample at 20% error floors.

## What could change the answer?

- Each early patch may mix redshifted blackbody spectra from 3,000 to 50,000 K at redshift 1.895. Extinction follows a power law in rest wavelength relative to 550 nm with an exponent from −1.6 to −0.7 and 0 to 1.5 magnitudes at the reference wavelength. The calculation uses photon-weighted AB averages with trapezoidal integration of the tabulated throughput divided by wavelength.
- The bound concerns this continuum family. A strong line seen only in F140W, changing magnification, or a shift in the reference images could alter the inference. Moving the two interval endpoints toward one another by about 6.1 nJy each removes the primary discrepancy.
- An independent team could repeat the image subtraction on the MAST exposures. Later observations in a single filter can test persistence. These data alone cannot establish the physical cause, the transient class or a change in radius.

## Run the test

Use Python 3.11 with its standard library. [Photometry](phot.tsv) comes from the visit rows and image A F150W measurements in [Skydex type6](https://github.com/macrogrants/skydex/tree/main/findings/code/macs0416-system6/type6). The [Hubble](HST_WFC3_IR.F140W.dat) and [Webb](JWST_NIRCam.F150W.dat) tables contain wavelengths in angstroms and dimensionless transmission from the SVO Filter Profile Service for [F140W](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=HST/WFC3_IR.F140W) and [F150W](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/NIRCam.F150W).

```sh
python3 verify.py HST_WFC3_IR.F140W.dat JWST_NIRCam.F150W.dat phot.tsv
```

Omit the last argument to use the embedded copy, as in the reported run.

## Verification status

Gemini supplied the [script](verify.py) and [report excerpt](reported-output.txt). The export dropped some spacing and multiplication signs, so `KJ` in the table means `K × J`. We checked the code syntax, the script and data digests, and all 14 embedded photometry rows. Independent execution and external review of this bound are pending. The numerical search uses floating point with a safety factor. Its last digits have no observational significance. [Checksums](SHA256SUMS)

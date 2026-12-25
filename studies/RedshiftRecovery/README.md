# Can a redshift fit recover a known velocity after the bins change?

[See the three-catalog test that keeps all edge objects](../RedshiftShells/README.md)

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**When the same galaxies stayed together, the fit recovered nearly the entire injected signal. Reassigning them by their shifted redshifts left a response of just 0.000048.** This is a controlled comparison of two ways to process DESI bright galaxies. The response measures sensitivity to an artificial signal. It gives no estimate of the actual speed of the Solar System.

## What changed between the two runs

Use the [DESI DR1 catalog](https://data.desi.lbl.gov/doc/releases/dr1/) of 300,043 bright galaxies. Shift each redshift in the direction of the cosmic microwave background dipole and repeat with the opposite sign. Each input has magnitude 369.82 km/s. Project the difference of fitted velocities onto the injection axis and divide by twice that magnitude. A response of 1 means full recovery along the axis.

| Membership of the redshift bins | Positive input count | Negative input count | Reported response |
|---|---:|---:|---:|
| Fixed before injection | 278,306 | 278,306 | 0.9999996126 |
| Reassigned after injection | 278,765 | 277,823 | 0.0000475394 |

The prespecified test required the first value between 0.90 and 1.10 and the absolute second value below 0.10. Both runs use 2,800 bins of width 0.0001, with the two outer strips dropped. Membership at the edges changes too. This test cannot separate that effect from movement across interior boundaries. The [published analysis](https://arxiv.org/abs/2608.30914) discusses several populations. Its Table III summarizes mock realizations. We have no evidence here of the authors’ precise binning implementation, and this result cannot be extended to their quasars.

## Reconstruct the inputs

The input uses total WEIGHT and the Galactic direction (264.021°, 48.253°). The shell mean uses the first power of the weight. Squared residuals use the square of the weight normalized within each shell. [DZ01.txt](DZ01.txt) stores the upper triangle of a symmetric matrix for each of five fits. Each row begins with a label, count of objects and count of occupied bins.

Use Python 3.11 and NumPy for the fit. To rebuild the moments separately, place [prepare_desi.py](prepare_desi.py) and the [north](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/BGS_BRIGHT-21.5_NGC_clustering.dat.fits) and [south](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/BGS_BRIGHT-21.5_SGC_clustering.dat.fits) FITS files in an empty directory with NumPy and Astropy. Run `python3 prepare_desi.py`. The program checks the file digests and writes DZ01.txt. Compare the rebuilt table with the frozen one before fitting. Different numerical libraries may change the last digits. The fit reads its embedded frozen copy. Gemini worked from the supplied matrices. An independent test should start with the FITS files and evaluate the residuals object by object.

The text export lost a space in the printed gradient label. Restoring that space recovered the declared 19,349 bytes and original digest. The expressions used for fitting are unchanged.

## Verification status

The [script](verify.py) matches the byte count and SHA-256 in the delivery. The [output](reported-output.txt) is an extract from Gemini’s report. Independent numerical replication is pending.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

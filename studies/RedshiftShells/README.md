# Can redshift grouping hide an injected velocity even when every object stays in the catalog?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**All three catalogs recovered nearly the entire injected signal when each object kept its original group.** After moving objects into new redshift shells, the largest reported absolute response was 0.001128. Keeping every object in the catalog did little to restore sensitivity.

[The bright-galaxy experiment](../RedshiftRecovery/README.md) left a question open. Could objects lost at the catalog edges explain the weak response? This follow-up compares luminous red galaxies, emission-line galaxies and quasars from [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/). The retained-object control addresses that question within this specific fit.

## What changed

We shifted redshifts using two opposite artificial velocities of 369.82 km/s along the cosmic microwave background dipole axis at Galactic coordinates (264.021°, 48.253°). For each pair of fits, we projected the velocity difference onto that axis and divided by 739.64 km/s. The dimensionless response is 1 for full recovery and 0 for no recovery along that axis. Small negative values mean a small reversal.

- **FIX** groups objects by their original redshift and removes three shells from each edge.
- **OBS** uses the shifted redshift and the same edge cut.
- **ALL** groups by shifted redshift and keeps every parent object, including new edge shells.

| Tracer | Parent objects | Shells | FIX | OBS | ALL |
|---|---:|---:|---:|---:|---:|
| LRG | 2,138,627 | 280 | +0.99999865 | +0.00001312 | +0.00112772 |
| ELG_LOPnotqso | 2,432,072 | 240 | +1.00000040 | -0.00075776 | +0.00100778 |
| QSO | 856,831 | 390 | +0.99999929 | -0.00055476 | +0.00017342 |

Gemini reported that the 18 fits passed all nine criteria set before fitting. Every FIX value had to lie in [0.90, 1.10], and every OBS and ALL response had to have magnitude below 0.10. The table gives the original shell count. ALL gives even a sparsely populated new edge shell the weight of an interior shell. The comparison also changes those weights.

## What the experiment can establish

The test measures sensitivity to a known input along one direction. It does not estimate the Solar System’s velocity or identify the implementation used by [Wu and Xia](https://arxiv.org/abs/2608.30914). Their simulation and calibration choices matter. A synthetic example in the log recovers much more of the signal with wider shells. The result depends on the grouping rule, shell widths and data distribution.

An independent team can apply the published estimator object by object, compare against the original analysis software and repeat the injections along three independent directions. A failure of any of the nine criteria on the same inputs would overturn this result.

## Data and reproduction

Python 3, NumPy and SciPy are required for the fit. Gemini received [18 frozen moment matrices](DZ02.txt), prepared from the original catalogs using total WEIGHT. The matrices include both injection signs for the three treatments and three tracers. Each row gives a label, object count, occupied shell count and 66 upper-triangle entries of a symmetric 11 × 11 matrix.

To reconstruct the input separately, place [prepare_desi_three.py](prepare_desi_three.py) and these six FITS files in a clean directory with Astropy and NumPy. Run `python3 prepare_desi_three.py`. The script checks the original file hashes before writing DZ02.txt. Preserve the frozen file for comparison. Numerical libraries may change the last digits.

- LRG  [NGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/LRG_NGC_clustering.dat.fits) · [SGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/LRG_SGC_clustering.dat.fits)
- ELG_LOPnotqso  [NGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/ELG_LOPnotqso_NGC_clustering.dat.fits) · [SGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/ELG_LOPnotqso_SGC_clustering.dat.fits)
- QSO  [NGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/QSO_NGC_clustering.dat.fits) · [SGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/QSO_SGC_clustering.dat.fits)

## Verification status

The [script](verify.py) matches the byte count and SHA-256 in the delivery. The [output](reported-output.txt) is an extract from Gemini’s report. Independent numerical replication is pending.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

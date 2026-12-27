# What can the DESI joint distance region exclude?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

The reported 95% joint region contains a never-accelerating flat expansion history **in all seven tests**. This limits what this particular region can exclude.

The test used six DESI DR2 anisotropic distance pairs with their covariance. It excluded external calibrations, supernovae, the microwave background and the low-redshift isotropic point. A single admissible history after any deletion sufficed to defeat the proposed exclusion.

| Data retained | Squared distance of witness | 95% cutoff |
| --- | ---: | ---: |
| All six pairs | 11.473 | 21.026 |
| Omit z = 0.510 | 11.462 | 18.307 |
| Omit z = 0.706 | 8.382 | 18.307 |
| Omit z = 0.934 | 2.195 | 18.307 |
| Omit z = 1.321 | 11.148 | 18.307 |
| Omit z = 1.484 | 10.973 | 18.307 |
| Omit z = 2.330 | 11.473 | 18.307 |

For x = ln(1 + z), flat geometry makes the derivative of transverse distance in sound-horizon units equal to (1 + z) times radial distance in those units. Never accelerating requires that derivative to be positive and non-increasing. The output gives the explicit witness for the most influential deletion at z = 0.934.

**This result does not refute cosmic acceleration.** A simultaneous region in 10 or 12 dimensions answers a different question from a targeted acceleration statistic. Independent reconstruction of the witnesses with the DESI likelihood would test the reported compatibility.

## Data and verification

[DESI DR2](https://arxiv.org/abs/2503.14738) · [Cobaya Gaussian BAO tables](https://github.com/CobayaSampler/bao_data/tree/master/desi_bao_dr2) · [Targeted tests / 定向检验](https://arxiv.org/abs/2610.40785)

[Reported output](reported-output.txt) · [Code listing](audit.py) · [SHA-256](SHA256SUMS)

The script matches the SHA-256 listed in the report and contains the inputs. For an independent check, review it and use an isolated environment with Python 3.9+, NumPy, SciPy.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 audit.py
~~~

Gemini supplied the analysis and output. Editorial checks covered provenance and claim scope. The calculations have not been independently rerun.

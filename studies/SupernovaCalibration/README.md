# A supernova calibration gap across three light-curve fits

[中文](README.zh-CN.md) · [Reported output](reported-output.txt) · [Input preparation](prepare.py) · [Analysis](verify.py)

**The gap survives a change of fit and removal of SN 2007af. It weakens when a second supernova is removed.** These are reported point estimates from one shared sample. The calculation has not been independently reproduced. The code export differs from the source digest in the report.

[Melchiorri](https://arxiv.org/abs/2612.25044) had already reported a gap between two subsets of 35 Type Ia supernovae. This comparison asks whether it persists if the standardized magnitudes change while distances, sample membership and weights stay fixed.

## The six comparisons

The entries are differences in calibrated absolute magnitude, in mag. A positive difference means that the group outside the overlap has a fainter mean absolute magnitude. The threshold of +0.075 mag was set before the comparison and applies to **each point estimate**. It is an effect-size cutoff, with no requirement on the lower confidence limit.

| Standardization | All 35, 10 versus 25 | Exclude SN 2007af, 9 versus 25 | Also exclude SN 2018gv, 8 versus 25 |
|---|---:|---:|---:|
| Pantheon+ | +0.151009 | +0.116420 | +0.090530 |
| SALT3 | +0.130715 | +0.108278 | **+0.067503** |
| CSP | +0.134073 | +0.104559 | **+0.067612** |
| Reported standard error | 0.049787 | 0.053225 | 0.056984 |

Only the first two numerical columns count toward the six comparisons. All six clear the threshold. The last column is an exploratory stress test. Two of the three estimates then fall below the cutoff. The error bars are substantial, and the weakest primary estimate is less than one standard error above the cutoff.

## How to read the comparison

* Start with the 35 entries in [Li et al., Table 3](https://arxiv.org/pdf/2504.08921v1). Of the 27 labels in [Dhawan et al., Fig. 9](https://arxiv.org/pdf/2612.05932v1), 25 overlap. SN 1991T and SN 2020nlb are outside the 35. Match normalized SN names and check hosts. Row order varies.
* For each fit, subtract the host distance modulus from the corrected apparent magnitude. Use Li's individual magnitude variances and include the shared tip-of-the-red-giant-branch distance uncertainty within each host. Compute generalized least-squares means separately and subtract the overlap mean from the other mean. Retain the cross-group covariance from NGC 1404 in the uncertainty.
* Some records in the fit tables appear to use fallback magnitudes. Removing the six rows flagged across the tables leaves all six estimates above the cutoff under that separate sensitivity check. See the output for alternative weights and the smaller BayeSN comparison.

The fit tables share observations and distances. This does not establish selection bias, supply independent detections, measure a new Hubble constant or resolve the Hubble tension. An independent team could freeze the names first, fit the original light curves blind to group membership and report both the single- and double-removal comparisons.

## Reproduction and provenance

1. In this folder save the [Li PDF](https://arxiv.org/pdf/2504.08921v1) as `2504.08921.pdf`. Create `H0/` and save the [Dhawan PDF](https://arxiv.org/pdf/2612.05932v1) there as `2612.05932.pdf`.
2. From the [pinned H0DN data directory](https://github.com/StefCas789/H0DN/tree/cc0a4b9f36e65470d514f254a3c5cffa463fbd94/data) save the original bytes of `sn1a_calib.dat`, `rung3_salt3.dat`, `sn1a_cal_csp_burns.dat` and `sn1a_calib_bayessn.dat` under `H0/`. See the [network analysis](https://arxiv.org/abs/2510.23823) for context.
3. With Poppler's `pdftotext`, Python 3.11 and NumPy installed, run `python3 prepare.py` and then `python3 verify.py`. The first script checks source hashes and extraction layout. The second prints the individual matches and all comparisons. The output excerpt omits the upstream rows.

Gemini supplied the analysis and reported output. The delivered source decoded to 26,232 bytes instead of 26,234. The [integrity note](integrity.md) records both digests. This package reads the data locally in place of embedding third-party tables. The input extraction reproduced the exact supplied snapshot and the Python source parsed. The numerical analysis was not rerun for this release.

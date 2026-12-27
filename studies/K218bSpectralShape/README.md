# A straight-line test for K2-18 b

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**Preliminary.** In one JWST transit, all three reductions retained curvature after any adjacent pair of channels was dropped. The shape alone cannot identify a molecule.

Each pipeline could adjust its own offset and slope. The test allowed a pointwise error envelope of twice the reported uncertainties. A straight line fitting within that envelope after any deletion would defeat the claim. A shared nonlinear profile also had to fit all three pipelines after adjustment.

| Required error multiplier | All 28 channels | Without 5.125 and 5.375 μm |
| --- | ---: | ---: |
| Separate lines, all pipelines | 4.516 | 2.512 |
| One shared profile plus separate lines | 1.639 | 1.235 |

Across the full spectrum and 27 deletions, the smallest joint requirement for straight lines was 2.512 and the largest for the shared profile was 1.639. These are deterministic tolerances. The three reductions share photons and may share instrumental structure. An independent transit and a treatment of correlated errors are needed to investigate the origin.

## Data and verification

[Luque et al. (2025), Zenodo](https://zenodo.org/records/15685551) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · `transmission_spectra/MIRI` · Eureka!, exoTEDRF, SPARTA · R70

[Reported output](reported-output.txt) · [Code listing](transcription.py.txt) · [SHA-256](SHA256SUMS)

**The original script could not be authenticated.** The report states 16,771 bytes. The exported listing has 16,756 bytes and the original digest was unavailable. Its three embedded spectra match the public CSV files byte for byte. The checksums identify only the archived files here.

Gemini supplied the analysis and output. Editorial checks covered provenance and claim scope. The calculations have not been independently rerun.

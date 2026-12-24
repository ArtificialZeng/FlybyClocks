# Which distance point clears both expansion-speed thresholds?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**One point clears both thresholds in the seven-point fit. Neither six-point comparison does.** For the fixed intermediate redshift 0.706, Gemini reports a minimum decline of 14.2053% from the early point and a minimum rebound of 2.2336% toward the late point. The rebound clears its threshold by only 0.2336 percentage points.

| Input | Late endpoint | Fixed interior points passing both tests |
|---|---:|---|
| Joint DR2α + Unite distances | 0.295 | 0.706 only |
| Joint distances with the lowest redshift removed | 0.510 | None |
| DESI DR2 radial distances without supernovae | 0.510 | None |

## The test

Write D for the tabulated radial distance in sound-horizon units and u = 1 / [(1 + z) D]. For a common ruler, u scales with the time derivative of the scale factor. From early z = 2.330 to a fixed interior point i, require 1 − uᵢ/uₑ > 10%. From i to the late endpoint require uₗ/uᵢ − 1 > 2%. Both must hold when every D can move independently by up to twice its listed error. The index must be the same throughout. The test does not require that i always be the slowest point. Three points can take that rank within the joint table’s allowed ranges.

The [joint fit, Table I](https://arxiv.org/abs/2611.37391v1) includes model assumptions and shared information. The [DESI-only comparison](https://arxiv.org/abs/2610.40785v1) lacks a radial measurement at 0.295. Columns give redshift, joint distance and error, then DESI distance and error. The missing entry stays NA.

## Limits

Removing one endpoint changes the length of the rebound interval. The controls show why these bounds do not transfer directly to the shorter interval. Independent error ranges have no assigned joint confidence level. The calculation cannot locate a unique physical transition or establish new physics. A separate low-redshift radial measurement and its covariance with other bins could test the rebound independently of this joint fit.

## Check the result

The [input](data.txt) matches the bytes embedded in the [script](verify.py). Both SHA-256 digests match the Gemini delivery. The [reported output](reported-output.txt) comes from Gemini’s report. Independent numerical replication is pending. Run from this directory with Python 3.11 or later using the standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

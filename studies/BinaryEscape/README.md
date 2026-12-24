# Which wide binaries still exceed the escape speed?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md) · [Python](verify.py) · [Reported output / 日志](reported-output.txt) · [SHA-256](SHA256SUMS)

**Two of ten selected pairs cross the 50 m/s threshold in the one-error test. Neither crosses it when the error ranges are doubled.** The most informative follow-up differs between the two systems. A better distance measurement could change the result for pair 53. Even putting both stars at the same line-of-sight distance leaves pair 3 above the threshold in the primary test.

| Pair in Table 5 | Smallest additional change in radial speed | Favorable rounding | At twice the quoted errors |
|---|---:|---:|---:|
| 53 | 209.482 m/s | 205.909 m/s | 0 m/s |
| 3 | 93.010 m/s | 91.056 m/s | 0 m/s |
| Other eight | 0 m/s | 0 m/s | 0 m/s |

## What the numbers measure

We fixed the ten high-speed candidates in Table 5 of [Chae et al., version 5](https://arxiv.org/abs/2601.21728v5) before testing. The question was whether **any** pair would still need strictly more than 50 m/s of extra radial-speed reduction after making all of the following favorable assumptions together.

* Allow each separation and velocity component to move independently by one tabulated error toward zero.
* Increase the combined stellar mass by 10% and use a constant effective gravity of 1.5 times Newton's value.
* Check rounding by moving every input by half a unit in the last printed place.

For a separation r and mass M after these shifts, the largest allowed radial speed is the square root of the difference between 2 × 1.5 GM/r and the squared transverse speed. Subtract this cap from the absolute radial speed and clip negative results to zero. A negative radicand means no radial change can suffice. Equality corresponds to zero orbital energy. A bound two-body orbit requires negative energy.

## What could change the conclusion?

For 53, the reported smallest line-of-sight separation in the primary test is 42.7 thousand au. A value at or below 26.205 thousand au could bring the correction down to 50 m/s or less with the other inputs at their favorable limits. For 3, prioritize repeated high-resolution spectra, checking for a hidden companion and velocity offsets. For both, the doubled-error test already shows how this conclusion can disappear.

The error ranges have no joint confidence level. The sample was selected for high speeds. These calculations cannot establish that either pair is unbound or distinguish gravity theories. A constant multiplier omits environmental effects.

## Reproduction and status

The [input](verify.py) transcribes Tables 3 and 5 in the order ID, transverse speed and error, signed radial velocity and error (km/s), projected separation and error, signed depth and error (thousand au), then the two masses (solar units). Run `python3 verify.py` with the Python standard library. The [reported output](reported-output.txt) uses km/s and includes the ten individual results, alternative gravity factors and thresholds.

Gemini App supplied the calculations, code and self-check. We checked the source mapping, input bytes and program digest. The output is transcribed from the report. Independent numerical replication and new measurements are pending.

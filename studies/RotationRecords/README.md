# Could a replay of Earth’s fastest months reach the old UTC limit?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**Gemini reports a peak of +0.311 seconds by January 1, 2030 when each month borrows its fastest historical counterpart. Allowing a January to behave like a July changes the answer to +1.007 seconds.** Both figures refer to UT1−UTC sampled at midnight UTC. The difference shows how much the choice of months matters.

UT1 tracks Earth's rotation. UTC is civil time. The experiment uses the positive side of the old ±0.9 s limit as a historical benchmark. It makes no prediction about a leap second. [Resolution 5 of the 28th CGPM](https://www.bipm.org/en/cgpm-2026/resolution-5) sets May 20, 2027 for continuous UTC and a maximum absolute difference of 3,600 seconds.

## A calendar made of records

Start from UT1−UTC = −0.0546810 s on November 1, 2026. Hold TAI−UTC at 37 seconds. For each of the next 38 months, choose any of 658 historical months from January 1972 through October 2026 with the same month number and length. Reuse is allowed.

Compute each month's change in UT1−TAI from the first midnight to the next month's first midnight. This removes the 27 historical leap seconds from the changes. To find a peak inside a month, add the biggest within-month gain to the highest possible starting value. **Only the net change can pass to the next month.** An early lead that disappeared by month end cannot be carried forward.

| Rule for choosing months | Largest reported UT1−UTC at midnight |
| --- | ---: |
| Match month and length | +0.3108499 s |
| Allow 28-day and 29-day Februaries to substitute for each other | +0.3237261 s |
| Match length alone | +1.0074600 s |
| Keep historical runs of 12, 12, 12 and 2 months, matching the calendar | +0.1824642 s |

The largest midnight value in 2029 itself is +0.3102275 s on December 31 under the first rule. The final midnight is 0.5891501 s short of +0.9 s. A **further** uniform gain of about 0.5092 milliseconds per day over 1,157 days would close that gap. A separate stress test that moves individual observations independently by up to three quoted errors gives a daily upper bound of +0.3214196 s. This is a sensitivity test without a probability interpretation.

## What could break the comparison?

A future month may outperform every matching month in the archive. Section 7 of the [output](reported-output.txt) gives separate records for the net change and the peak gain. Compare new IERS observations to those records before applying the historical bound. This experiment cannot establish a physical speed limit or adjudicate [Agnew's geophysical projection](https://doi.org/10.1038/s41586-024-07170-0). An [earlier study](../EarthRotation/README.md) compared predictive errors.

## Inputs

The last row of [utc.tsv](utc.tsv) supplies the starting value only. To rebuild the table in a separate directory, save [IERS 20 C04](https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now) as `full.dat` and the [USNO time offsets](https://maia.usno.navy.mil/ser7/tai-utc.dat) as `tai-utc.dat`. Copy [extract.py](extract.py) there and run `python3 extract.py`. Current releases can differ from the snapshots. Compare the printed SHA-256 values.

| Frozen input | SHA-256 |
| --- | --- |
| full.dat | `bbdf5a01b718c80d3cbf7daff3891e12e9fa83f3a6384f1ebeb74b7c86f39263` |
| tai-utc.dat | `3524e1ae34d67e858873a89e59983bbc5bd100221da898e796c1b36036a310c3` |

## Verification status

Gemini supplied the [script](verify.py) and [reported output](reported-output.txt). The code parses. Its digest, the [input table](utc.tsv) digest and 27 embedded spot checks match the supplied materials. We have not independently run the numerical analysis. External review is pending. Run `python3 verify.py utc.tsv` here with Python 3.11 and the standard library. [File checksums](SHA256SUMS) cover this directory.

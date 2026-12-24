# Did a pre-release list pick out measurable microlensing events?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**Eight of 17 events on the published shortlist cleared the catalog test, compared with two of 39 off the list.** This provisional result suggests the shortlist could help prioritize follow-up. Nine of the named events failed to clear this test. The delivered program and the report have different source digests, so the numbers below await independent replication.

| Rule | Named | Other |
|---|---:|---:|
| Primary, adjusted signal above 3 | 8/17 | 2/39 |
| Formal errors only | 10/17 | 3/39 |
| Adjusted signal above 5 | 4/17 | 1/39 |
| Matched events only, adjusted signal above 3 | 8/15 | 2/29 |

## What counts as a hit

[Wicker et al.](https://arxiv.org/abs/2611.24561v1) identified 47 high-confidence model branches across 17 events before the release. Each of the 56 events gets one vote. Require a unique sky match within two arcseconds and a peak-time difference at most 30 days. Divide the positive angular Einstein radius by its catalog error multiplied by the larger of 1 and the square root of the reduced chi-square. Require a ratio strictly above 3. Count missing or unusable entries as unavailable for follow-up. This rule tests catalog utility. It cannot establish physical absence, identify a black hole or reproduce the official visual cuts.

The reported one-sided Fisher test gives p = 0.000533 against the 0.05 cutoff. Gaia18cjk illustrates a disagreement. The positions differ by 0.233 arcseconds, but the peak times differ by almost 49 days. The two samples also share underlying photometry. A separate epoch-level fit would be a stronger check.

## Sources and input

A rows give the Gaia name suffix, shortlist flag, coordinates in degrees and peak time in HJD minus 2450000 from Appendix A. B rows give the source ID as text, sky position, Level 0 peak time in BJD TCB minus 2455197.5, Level 3 Einstein radius, error and reduced chi-square. The 45 B rows are the wide-box candidates from the [Gaia DR4 catalog](https://arxiv.org/abs/2612.04044v1), before the angular cut. Keep rows within 0.10 degrees in right ascension and 0.01 degrees in declination of any A row. See the [field definitions](https://gaia.aip.de/metadata/gaiadr4/vari_microlensing/) and the [earlier error-scaling audit](https://slopdealer.com/research/papers/as-013/).

```sql
SELECT v.source_id, a.ra, a.dec, v.paczynski0_tmax,
       v.paczynski3_einstein_radius, v.paczynski3_einstein_radius_error,
       v.paczynski3_chi2_dof
FROM gaiadr4.vari_microlensing AS v
LEFT OUTER JOIN gaiadr4.all_source_astrometry AS a ON v.source_id = a.source_id
```

This work uses data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). National institutions, especially those participating in the Gaia Multilateral Agreement, fund DPAC.

## Check the result

The [input](data.txt) matches the bytes embedded in the [script](verify.py). **The code digest differs.** The delivered report specifies 21,635 bytes with SHA-256 `d76a81a6687ddc8f91753f885f1cb8b3ab7f0369c40b0c5e983ca2199cf80197`. The exported source parses but contains 21,622 bytes with SHA-256 `fce98e806aa41611eec565774c8dc6a746575b67f798bb1984e33177f44624ff`. The 6,915-byte input matches the original frozen extract. Treat the results as provisional. The [reported output](reported-output.txt) comes from Gemini’s report. Independent numerical replication is pending. Run from this directory with Python 3.11 or later using the standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

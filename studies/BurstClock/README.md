# When could two clocks for FRB 20240209A disagree?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md) · [Python](verify.py) · [Reported output / 日志](reported-output.txt) · [SHA-256](SHA256SUMS)

**Late April through early July 2027 is a candidate observing window.** In a fit to 2024–25 arrivals, a drifting activity period and a constant one put the source in different phases. Both versions of the drifting fit favor greater activity from roughly April 26 to July 5 relative to the constant-period fit. This is a prospective test. There is no guarantee of a burst.

| Input | Constant period | Quadratic phase | Integrated linear period |
|---|---:|---:|---:|
| 154 arrivals | −0.110 | +0.271 | +0.382 |
| 120 active days | −0.098 | +0.339 | +0.287 |
| 35 occupied 15-day bins | −0.120 | −0.048 | −0.148 |

These are reported mean cosine scores, with each half-year held out once and weighted equally. Larger values mean closer alignment with the peak fitted using the other three half-years. The integrated model beat the constant model in both prespecified rows. With one observation per active day the quadratic model scored higher still. Grouping by 15 days reverses the comparison with the constant model.

## Why this may fail

For a period that grows linearly with time, integrate its reciprocal to get phase. Fit the initial period over 130–210 days and the rate over −0.30 to +0.30 days per day. For the raw and daily series Gemini reported positive rates of 0.200 and 0.190. Extrapolating either fit back to the earliest, excluded burst in 2022 gives a physically impossible negative period. These estimates describe a limited interval. They establish neither stellar spin evolution nor a detection significance corrected for clustering and exposure.

## Evidence

[Table 1 of Pearlman et al.](https://arxiv.org/abs/2611.25797v1) supplies 155 topocentric arrival times at 400 MHz in UTC and their signal-to-noise ratios. Follow section 4.1 in dropping B1 for the primary test. The daily series takes the median arrival in each occupied UTC day. See the [clustering study](https://arxiv.org/abs/2611.25704) for an important alternative explanation.

Use Python 3 with NumPy and SciPy and run `python3 verify.py`. The transcribed data and decoded program match the reported digests. The log comes from Gemini App. Independent replication needs later CHIME arrivals and observing exposure, including days when the telescope could have seen a burst. Gaps in coverage cannot be treated as silence.

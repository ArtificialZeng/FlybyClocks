# What mass estimates can establish

[English](README.md) · [简体中文](README.zh-CN.md) · [Astronomy](../../README.md) · [Bilingual CSV](records.csv)

> Gemini (Carbon, High) analysed public sources for these notes. The figures have not been independently recalculated for publication. Some records revisit the same data or report results from the cited authors.

- [186 · The largest black hole estimate was not the clearest case above 100 solar masses](#r186)
- [195 · Fifteen small planets had mass entries. Ten came from their radii.](#r195)

<a id="r186"></a>

## 186 · The largest black hole estimate was not the clearest case above 100 solar masses

The largest median remnant mass in Table 4 of the GWTC-6.0 O4c observations is 124 times the mass of the Sun. Its 90% credible interval extends down to 98. A second event has a lower median of 115 solar masses, but its entire interval lies above 100.

Gemini identified **nine reported medians at or above 100 solar masses**. One is printed as exactly 100. Only one of the nine has a reported 90% credible interval entirely above the reference value.

| Event · 事件 | Median · 中位数（M☉） | 90% credible interval · 可信区间（M☉） |
|---|---:|---:|
| GW250208_112702 | 124 | 98–162 |
| GW250912_064008 | 115 | 102–131 |
| GW251013_024414 | 100 | 83–119 |

These are source-frame masses of the objects left after merger. Gravitational waves carry away energy, so the final mass differs from the sum of the two initial masses. An interval crossing 100 leaves both possibilities open. Counting intervals above that threshold cannot reveal the true number of remnants above it.

### Sources · 来源

[GWTC-6.0 observations, PDF pp. 2–3, 6, 9 and 11–13, Table 4](https://dcc.ligo.org/public/0207/P2600202/006/gwtc-6_results_arxiv.pdf). The 100-solar-mass reference comes from [the population study, Table 2](https://arxiv.org/pdf/2612.23189v1). The population study classifies the two initial components separately from the remnant comparison used here.

---

<a id="r195"></a>

## 195 · Fifteen small planets had mass entries. Ten came from their radii.

The NASA Exoplanet Archive listed a mass, radius and incident stellar flux for every planet in a sample of 15 transiting planets around 13 stars. **Only TRAPPIST-1 d and TRAPPIST-1 e** had a mass marked `Mass` and values for all three quantities with uncertainties on both sides and no limit flags.

The sample includes planets up to 1.6 Earth radii that receive 0.5 to 1.5 times the stellar energy per unit area that Earth receives from the Sun. These cutoffs were chosen for this comparison. They do not establish habitability.

| Composite record · 综合表记录 | Planets · 行星数 | Examples · 例子 |
|---|---:|---|
| Mass estimated from radius · 用半径推算质量 | 10 | TOI-700 e, Kepler-1652 b |
| Mass upper limit · 质量上限 | 3 | K2-3 d, LP 890-9 c |
| All three quantities have two-sided uncertainties · 三项参数均有双侧误差且不是限值 | 2 | TRAPPIST-1 d, TRAPPIST-1 e |

**What other records add**
In the composite table, `pl_bmassprov` identifies the source of the mass value. The separate `pl_bmasselim` flag identifies limits. Looking beyond the default rows in the archive's planetary systems table turns up two additional mass estimates with uncertainties for K2-3 d. Both rows lack incident flux. Neither meets the requirement that all three values and their uncertainties appear together. The two estimates concern the same planet.

The screen is sensitive to the cutoffs. Kepler-1652 b lies at the radius boundary and Kepler-62 f at the lower flux boundary. The extracts lack reference fields, so the labels cannot establish independent observations or settle conflicting estimates.

### Sources · 来源

[NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), `pscomppars` and `ps`, 26 December 2026. The accompanying archive contains the queries and rows used for this comparison.

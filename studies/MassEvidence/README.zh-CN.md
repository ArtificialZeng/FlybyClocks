# 质量估计的证据边界

[English](README.md) · [简体中文](README.zh-CN.md) · [天文学](../../README.zh-CN.md) · [双语清单 CSV](records.csv)

> 这些记录由 Gemini（Carbon，High）依据公开资料整理，发布时未独立复算。部分记录使用同一批数据，或转述所引文献的研究结果。

- [186 · 引力波目录中，多少个并合产物的质量估计达到太阳的 100 倍？](#r186)
- [195 · 15 颗小型凌星行星都有质量数值，其中多少来自半径推算？](#r195)

<a id="r186"></a>

## 186 · 引力波目录中，多少个并合产物的质量估计达到太阳的 100 倍？

GWTC-6.0 目录 O4c 观测段表 4 中，质量中位数最高的并合产物为太阳的 124 倍，90% 可信区间下限却是 98 倍。另一事件的中位数为 115 倍，整个区间都在 100 倍以上。

Gemini 在表中找到 **9 个质量中位数达到或超过 100 个太阳质量的并合产物**，其中一个表列中位数恰为 100。仅一个产物的 90% 可信区间整体超过这条线。

| Event · 事件 | Median · 中位数（M☉） | 90% credible interval · 可信区间（M☉） |
|---|---:|---:|
| GW250208_112702 | 124 | 98–162 |
| GW250912_064008 | 115 | 102–131 |
| GW251013_024414 | 100 | 83–119 |

表里列的是源参考系下并合后留下的天体质量。引力波带走了能量，残余质量与两颗初始黑洞的质量之和不同。可信区间跨过 100，说明两侧的数值都不能排除。区间整体过线的数量不能当作真实大质量产物的总数。

**Scope · 范围**  The catalog describes 67 candidates selected in the offline search and separately discusses an additional online candidate, GW250206_212530. The reports did not establish the denominator for usable remnant masses, so no fraction is quoted. 目录分别说明了 67 个离线筛选的主要候选和额外列出的在线候选 GW250206_212530。尚未确定具备可用残余质量估计的总数，故不报告比例。

### Sources · 来源

[GWTC-6.0 observations, PDF pp. 2–3, 6, 9 and 11–13, Table 4](https://dcc.ligo.org/public/0207/P2600202/006/gwtc-6_results_arxiv.pdf). The 100-solar-mass reference comes from [the population study, Table 2](https://arxiv.org/pdf/2612.23189v1). The population study classifies the two initial components separately from the remnant comparison used here.

---

<a id="r195"></a>

## 195 · 15 颗小型凌星行星都有质量数值，其中多少来自半径推算？

NASA 系外行星档案综合表为样本中的 15 颗凌星行星都列出了质量、半径和入射通量。它们分属 13 个恒星系统。**只有 TRAPPIST-1 d 和 TRAPPIST-1 e** 的质量来源标记为 `Mass`，三项参数均有双侧误差且未标为限值。

这次筛选取半径不超过地球 1.6 倍、单位面积接收的恒星辐射为地球 0.5 至 1.5 倍的行星。筛选范围仅供比较，不能据此判断行星宜居性。

| Composite record · 综合表记录 | Planets · 行星数 | Examples · 例子 |
|---|---:|---|
| Mass estimated from radius · 用半径推算质量 | 10 | TOI-700 e, Kepler-1652 b |
| Mass upper limit · 质量上限 | 3 | K2-3 d, LP 890-9 c |
| All three quantities have two-sided uncertainties · 三项参数均有双侧误差且不是限值 | 2 | TRAPPIST-1 d, TRAPPIST-1 e |

**其他文献记录补充了什么**
综合表的 `pl_bmassprov` 说明质量数值的来源，`pl_bmasselim` 标明它是否为限值。查看行星系统表的非首选记录后，K2-3 d 多出两条带误差的质量估计。两条都缺少同一行的入射通量，因此均未达到三项参数及误差同列的要求。两条记录对应同一颗行星。

结果对边界敏感。Kepler-1652 b 恰在半径上限，Kepler-62 f 恰在通量下限。所用摘录缺少参考文献字段，无法据此确认不同测量是否独立，或裁定哪条质量估计更可靠。

### Sources · 来源

[NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), `pscomppars` and `ps`, 26 December 2026. The accompanying archive contains the queries and rows used for this comparison.

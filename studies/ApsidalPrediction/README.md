# Two predictions for the direction of distant orbits

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**Both directions estimated on 21 objects score below a uniform circle when evaluated on four later additions.** The comparison is retrospective. It measures how well two simple angular predictions travel to the new objects. It cannot determine whether Planet Nine exists.

## Which orbits were held out?

[Siraj, Chyba and Tremaine, Figure 3 and Table 1](https://arxiv.org/abs/2604.25990v1) distinguish the 21-object sample from a 25-object update. The four additions are 2017 OF201, 2021 RR205, 2023 KQ14 and 2024 FX26. The names describe the set. The test uses the four new points without assigning names to them.

Gemini read their longitudes of perihelion from the vector markers, restoring the 242° offset in the figure. The reconstructed circular means for the 11, 21 and 25-object samples round to the published 58°, 67° and 58°. This checks the axis and grouping.

## How the predictions performed

Freeze each direction from the 21-object column and use a von Mises distribution centered there. The table gives the likelihood of the four angles divided by their likelihood under a uniform circle, at concentration κ = 1. A ratio below one favors the uniform prediction on these four points.

| Frozen center | Source of direction | Likelihood ratio | Log ratio |
|---|---|---:|---:|
| 67° | Circular mean | 0.0368 | −3.303 |
| 126° | Two-dimensional conditional fit | 0.0349 | −3.356 |

The log ratio equals κ times the sum of cosines of angular offsets, minus the number of objects times log I₀(κ). The reported cosine sum stays negative for both centers, for every omission of one new object, and under a ±1° reading error per point. Since I₀(κ) exceeds one for every positive κ, every such concentration loses at the two fixed centers.

## What could reverse the result?

The wider uncertainty interval around 67° contains directions for which the cosine sum can change sign. More importantly, **the score itself does not adjust for where surveys looked**, even for the center taken from a conditional fit. Discovery bias could change the comparison. A useful next test holds discovery position fixed and compares inward and outward orbital branches. A prospective check should freeze the selection rules before using a new Rubin Observatory sample.

The directions were reported after the additions were known. The likelihood ratios compare angular models only. The alternate catalogue values in the output include secondary sources and have not been independently confirmed.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

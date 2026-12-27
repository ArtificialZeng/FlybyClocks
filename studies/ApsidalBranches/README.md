# Which orbit did the telescope see?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

Two orbits can place a distant object at the same point while giving it opposite radial velocities. **For all four objects below, the old 126° clustering direction gives more weight to the reflected orbit than to the one observed.** This holds in a planar model at the adopted discovery epochs.

The [earlier comparison](../ApsidalPrediction/README.md) scored angles around the whole sky. Here we hold the discovery position fixed, following the two-branch argument in [Siraj, Chyba and Tremaine, equations 9–13 and Table 1](https://arxiv.org/abs/2604.25990v1). We keep the earlier sample's direction fixed throughout this retrospective test.

| Object | Perihelion longitude | Reflected longitude | Log score at κ = 1 |
| --- | ---: | ---: | ---: |
| 2017 OF201 | 306.32° | 123.80° | −1.433 |
| 2021 RR205 | 316.92° | 25.41° | −0.477 |
| 2023 KQ14 | 270.81° | 203.09° | −0.650 |
| 2024 FX26 | 192.92° | 103.59° | −0.301 |

For true anomaly ν, set ϖ′ = ϖ + 2ν modulo 360°. Give angle x weight f(x) = exp[κ cos(x − 126°)]. The score is the natural log of 2f(ϖ) / [f(ϖ) + f(ϖ′)]. Equal branch weights give zero. Each observed angle has a smaller cosine, so the joint score stays negative for every κ > 0, even after any one omission. Gemini reports a joint likelihood ratio of **0.057203** at κ = 1 for the table above. This ratio compares branch predictions and has no direct interpretation as a probability for Planet Nine.

## What if the fourth orbit is wrong?

With the alternate first three orbits in the script, even assigning 2024 FX26 the maximum possible cosine advantage of +2 leaves the slope at κ = 0 at most −0.919927. Concavity keeps the joint score negative. The alternate inputs carry the original report's “authoritative” label in the output. Treat them as sensitivity cases pending independent checks of the [MPC records](https://minorplanetcenter.net/) and [JPL orbits](https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html), particularly for 2024 FX26.

Only selection effects shared by the paired branches cancel. Motion-dependent detection, linking, stability cuts and sample choice still matter. An independent survey could inject both branches and measure the relative recovery rates. This test cannot establish or exclude Planet Nine.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

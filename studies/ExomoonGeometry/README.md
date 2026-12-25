# A correction to our search for hidden moons in twelve JWST transits

[Read the follow-up with the corrected Hill scale](../ExomoonWindows/README.md)

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**Correction to our protocol.** The original question gave Gemini the wrong conversion between period ratio and orbital size. We cannot use the main search to exclude a real moon around LP 890-9 c. This correction concerns our own instructions and leaves the [published JWST analysis](https://arxiv.org/abs/2609.05301) unchallenged.

## The scale that changed

Let r be the planet’s orbital period divided by the moon’s. For a circular orbit with negligible moon mass, combining Kepler’s law with the [Hill radius](https://iopscience.iop.org/article/10.3847/2041-8213/aa6bf2) gives the following ratios.

| Model | Moon semimajor axis divided by Hill radius |
|---|---|
| Original task and primary code | `(1 / (3 r²))^(1/3)` |
| Physical two-body conversion | `(3 / r²)^(1/3)` |

The conversion affects both projected separation and the range allowed by the size cuts. Gemini noted the problem, discussed the alternative and included a separate three-body example with the physical mass scale. Its main search function still uses the first row. A separate example cannot certify the full corrected search.

## What the archive demonstrates

The experiment asks whether a 0.15 Earth-radius moon could remain entirely behind or in front of the planet’s projected disk whenever it crossed the star, over twelve windows of 90 minutes on either side of transit. A second condition requires a first-harmonic Rayleigh statistic no larger than 1. This cutoff belongs to our test. The observational paper uses a continuous penalty and visit mean times. We used transit midpoints as a proxy.

Gemini reports examples in the original model where the projected disks hide all additional shadow but the phase statistic is about 1.33. The twelve visits sample alternate sides of the orbit unevenly. A low phase statistic and a hidden shadow are separate requirements. The physical search remains open. There is no detection, independent light-curve fit, or demonstration of long-term stability here.

The [discovery paper](https://arxiv.org/abs/2209.02831) provides transit geometry. Tables 3 and 4 of the [JWST study](https://doi.org/10.3847/1538-3881/aea21d) supply the times embedded in the code. See also [timing variations](https://arxiv.org/abs/2609.05312) and [stability limits](https://arxiv.org/abs/2005.06521). The next test must recompute the admissible orbital range, check the continuous transit windows and test dynamics separately.

Use Python, NumPy and SciPy. Running the program below reproduces the original specification, including its scaling error. The program’s printed physical labels should be read in that context.

## Verification status

The [script](verify.py) matches the byte count and SHA-256 in the delivery. The [output](reported-output.txt) is an extract from Gemini’s report. Independent numerical replication is pending.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

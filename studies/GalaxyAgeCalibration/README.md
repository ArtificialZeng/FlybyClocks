# A shared calibration error in 21 JWST galaxy ages

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**The age estimate agrees with the published summary. The significance does not.** Gemini recovered a median of 2.58 billion years from the [printed CIGALE age intervals for 21 galaxies](https://arxiv.org/abs/2612.18530v1). At zero added error the two reconstructions give 7.49σ and 10.25σ against a reference age of 700 million years. The paper reports 4.7σ. The difference prevents us from applying the thresholds below directly to the published statistic.

## Could one calibration error weaken the signal?

An age calibration shared by all galaxies can move every fitted age together. Averaging more objects cannot remove that shared error. We set a test before the calculation. Give the whole sample one random shift with a standard deviation of 0.10 dex in log age. Would both reconstructions fall below 3σ?

**Both stayed above 3σ**, refuting our test hypothesis. The last column gives the shared standard deviation that would bring each reconstruction to the 3σ boundary.

| Treatment of the combined log age | No extra error | 0.10 dex shared | At 3σ |
|---|---:|---:|---:|
| Original width | 7.49σ | 4.49σ | 0.1722 dex |
| Width scaled by 0.7397 | 10.25σ | 4.92σ | 0.1799 dex |

For comparison, giving each galaxy an **independent** 0.10 dex error leaves the original-width estimate at 6.97σ. A fixed bias would be a different experiment. The 0.10 dex value is a stress test. No calibration error was measured here.

## How to interpret the reconstruction

Following [Appendix B of the earlier method paper](https://arxiv.org/abs/2405.12665v2), use a Gaussian on either side of each printed log age, with the corresponding interval width divided by two. Multiply the 21 curves and normalize. This treats the measurements as constraints on a common parameter. Galaxies with distinct formation histories need not share one age.

The second calculation scales distances from the combined log median by the square root of the minimum combined chi-square divided by 20. This interpretation narrows the distribution. Its central interval runs from 1.98 to 3.35 billion years. For each treatment add one zero-mean Gaussian shift to the combined log age, then convert the probability below 700 million years to a one-sided Gaussian score.

The same output includes an [alternative stellar population fit](https://arxiv.org/abs/2601.16772v1) on the same objects. At 0.10 dex it gives 3.35σ and 3.20σ. The two fits share photometry and cannot count as independent confirmations.

## What would resolve the discrepancy?

Printed intervals leave the far tails unspecified. An independent test needs the original age likelihoods, the combination code and a definition of the reported tail probability. This exercise cannot establish that a galaxy predates the Universe. See also the [individual galaxy comparison](../GalaxyAgeCeilings/README.md).

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

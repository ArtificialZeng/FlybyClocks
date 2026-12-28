# What could a lead measurement tell us about DESI 1917?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**A small correction to strontium changes the answer.** Imagine that a future observation puts the star's lead abundance at or below −1.50. Using the published, uncorrected strontium and barium ranges, Gemini reports that seven models of the first stars could then supply **at most 89.6%** of the barium. Applying the +0.15 dex strontium correction listed in the discovery paper would allow **all** of it.

The actual upper limit is **+1.50**, three orders of magnitude less restrictive than this hypothetical test. No lead detection or identification of the source follows.

![Four lower bounds on lead abundance straddle the proposed threshold](bounds.svg)

## A test of one family of models

[Aguado et al., Table 1 and sections 4.4–4.5](https://arxiv.org/pdf/2612.29532) report unusually high strontium and barium relative to the iron limit in DESI 1917. They suggest that lead could help distinguish the origins of these elements. We ask how little lead could accompany the barium if it came from the seven zero-metallicity cases in [Banerjee, Qian and Heger, Table 2](https://arxiv.org/pdf/1711.05964).

The models describe a 25-solar-mass star before core collapse with different episodes of proton ingestion. The test allows any nonnegative mixture and arbitrary dilution with hydrogen. Within each row the elements must be retained in the published proportions. An outside source may supply any missing strontium without adding barium or lead. This deliberately generous assumption makes the test harder to fail.

The abundance scale is **A(X) = 12 + log₁₀(Nₓ/Nₕ)**, using numbers of atoms. One dex means a factor of ten. The main test allows A(Sr) from −0.70 to −0.44 and A(Ba) from −0.76 to −0.46 independently. Those are fixed ranges of one quoted error on either side, with no joint confidence level assigned.

## How deep would a lead observation need to go?

Each entry below is the reported minimum A(Pb) required for a specified share of the barium. An upper limit below that value rules out that share **under the assumptions in its row**. For partial shares, other sources may supply barium without any lead.

| Abundance assumptions | 100% of Ba | 90% of Ba | 50% of Ba |
| --- | ---: | ---: | ---: |
| Central estimates | −1.005 | −1.073 | −1.558 |
| Quoted ranges | **−1.376** | −1.495 | −2.560 |
| Same ranges, Sr raised by 0.15 dex | **−1.748** | −2.109 | −2.689 |
| Twice the quoted ranges | −2.396 | −2.471 | −3.074 |

In the main test the weakest lead signal comes from two yield rows. The cases with one proton ingestion of 0.00005 and 0.00001 solar masses supply 45.8% and 54.2% of the barium respectively. The mixture reaches the strontium ceiling and barium floor. The [program](verify.py) converts mass yields to atom counts and compares feasible mixtures against inequalities that bound every row. The [reported output](reported-output.txt) gives the coefficients and the attaining mixture.

A separate constraint comes from the amount of barium available. For one full event, the main abundance ranges allow at most **6.08 solar masses of hydrogen** in the mixture, even with extra strontium. The bound falls to **0.301** if the same yields must also provide all the strontium. These are hydrogen masses per event, with no estimate of the actual gas reservoir.

## What could change the conclusion?

The +0.15 dex correction is a sensitivity case. An independent atmosphere analysis could refine both abundances before observers pursue a deeper lead limit. A lead line such as [Pb I near 4058 Å](https://arxiv.org/abs/astro-ph/0208020) would need a target-specific sensitivity study. None of the hypothetical limits here is known to be attainable.

A supernova shock could change the pre-collapse yields. [Uneven mixing of ejecta](https://arxiv.org/abs/1505.07126) could change which elements reach the star. The result applies only to the seven rows and proportional retention. It leaves other first-star models, binary transfer and additional sources open.

## Verification status

Run **python3 [verify.py](verify.py)** with Python 3.11 or newer and the standard library. Gemini provided the program and [reported output](reported-output.txt). The desktop client crashed. A text export from the original conversation preserved the code and tables but lacked two embedded graphics and a link to an internal source. We made the figure above from the exported numbers. We checked the script digest, syntax and all seven input rows. Independent numerical replication and external review remain open. [Checksums](SHA256SUMS)

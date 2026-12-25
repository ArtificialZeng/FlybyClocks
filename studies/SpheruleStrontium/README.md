# How much sorting would let Allende material match two seafloor spherules?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**A mixture can match the two isotope measurements for either spherule if it can draw freely from the individual meteorite fractions. The answer changes when we limit how much of each fraction can survive relative to its neighbors.** In Gemini’s calculation, even a tenfold difference in retention fails for both spherules.

[Hyung, Jacobsen and Loeb](https://arxiv.org/abs/2612.19344) reported unusually high strontium-84 in two Pacific seafloor spherules. Some chemically separated components of the Allende meteorite have even higher values. They contain very little of their parent inclusion’s strontium. We asked how strongly a process would have to favor particular components to reproduce each spherule’s strontium-84 anomaly **and** its strontium-87 to strontium-86 ratio with the same mixture.

## Two constraints on a single mixture

For each of nine calcium–aluminum-rich inclusions, F limits the ratio between the most and least retained shares of its strontium-bearing fractions. At F = 1 they survive in their original proportions. At F = 10 a process could retain all of one fraction and only a tenth of another. Ten was our chosen test level. Nature could exceed it.

| Target | Observed ⁸⁷Sr/⁸⁶Sr interval | Lowest allowed μ⁸⁴Sr | Reported upper bound at F = 10 | Reported minimum F |
|---|---:|---:|---:|---:|
| S10 | 0.7080–0.7086 | 2,896 ppm | 617.05 ppm | 72.57 |
| IS17M-15 | 0.7061–0.7063 | 2,667 ppm | 541.09 ppm | 86.96 |

The observation intervals use the reported central values plus or minus two standard errors in each coordinate. S10 was measured in three sessions and IS17M-15 in one run. The rectangles do not have a specified joint confidence level. The upper bounds apply within each target’s ⁸⁷Sr/⁸⁶Sr interval.

The second isotope matters. Using μ⁸⁴Sr alone, the calculation gives minimum factors of 16.57 and 14.96. Requiring both isotope measurements together raises them to the last column. Omitting the high-blank Hank residue raises the two estimates to 82.11 and 98.46. The [reported log](reported-output.txt) includes boundary mixtures and unrestricted counterexamples.

## How to challenge the result

- Use the 44 distinct fractions in [Charlier et al., Table S4](https://isotoparium.org/s/26_CharlierTissot_2021_Science_Advances.pdf) and the two targets in [Table 2 of the spherule paper](https://arxiv.org/pdf/2612.19344). The input contains 46 rows. Two are repeat measurements. The analysis uses the VUW versions of those two fractions and tests the Bremen alternatives separately.
- Weight the isotope coordinates by their contributions of ⁸⁶Sr. The inventory proxy uses the total strontium in each aliquot, in nanograms. Allow separate amounts of each inclusion, independent shifts within the tabulated isotope errors and an additional background with μ⁸⁴Sr from −300 to +300 ppm and ⁸⁷Sr/⁸⁶Sr from 0.6990 to 0.7300.
- A single recipe meeting both intervals for either target with F at most 10 would refute the claim. The reported bounds apply to the linear inventory model. The nonlinear check in the code tests selected Hank mixtures and does not establish a global nonlinear minimum.

**The physical origin remains unresolved.** Laboratory leaching fractions may differ from components separated by natural processes. Reconstructing the original inventory requires information about recovery and sample splitting. Measurement uncertainty between sessions also matters. Other meteoritic or terrestrial sources remain possible. This analysis establishes no connection to the 2014 fireball and supplies no independent evidence of an extrasolar origin.

Independent laboratories could check archived splits against blind controls and compare the required enrichment with measurements of individual mineral grains.

## Files and reproduction

Use Python 3.10 or later with NumPy and SciPy. [SR03.txt](SR03.txt) is the supplied numerical input. To rebuild it separately, download the linked Charlier article with supplements as cai.pdf, run `pdftotext -layout cai.pdf cai.txt` and use [extract_cai.py](extract_cai.py) in a clean directory. Compare that output with the archived input. The supplied table was extracted locally. Gemini used that table and could not independently retrieve the full supplement. The spherule targets are in the TARGETS block of the script.

## Verification status

The [script](verify.py) matches the byte count and SHA-256 in the delivery. The [output](reported-output.txt) is an extract from Gemini’s report. Independent numerical replication is pending.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

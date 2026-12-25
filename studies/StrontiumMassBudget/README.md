# Can the proposed mixture fit into a gram of seafloor spherule?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

[Earlier work](../SpheruleStrontium/README.md) found mixtures that match two strontium isotope ratios in each of two Pacific seafloor spherules. **Those mixtures face a mass constraint.** The most useful isotope anomaly in the Allende meteorite dataset occurs in a residue containing only 2.11 micrograms of strontium per gram. Even free selection among all 44 measured fractions leaves too little room to supply the observed amount of strontium at those average concentrations.

## A one-gram test

We scale each spherule to one gram for comparison. The samples themselves are much smaller. Gemini reported these minima for mixtures that simultaneously match the strontium concentration, the strontium-84 anomaly and the strontium-87 to strontium-86 ratio.

| Target | Observed Sr (µg/g) | Least mass required (g per g) | Sr ceiling for a one-gram fit (µg/g) | Uniform Sr enrichment needed in the 44 fractions |
|---|---:|---:|---:|---:|
| S10 | 447 | 6.69 | 66.78 | 6.70× |
| IS17M-15 | 1,131 | 15.45 | 73.22 | 15.46× |

The first limiting mixture uses 14.12 µg of Sr from the final Hank residue and 432.88 µg of background Sr. The second uses 32.59 and 1,098.41 µg respectively. The background may be pure strontium. Giving that background **zero mass** still leaves reported minima of 6.69 and 15.45 g to two decimals. The last column changes the concentration of all 44 fractions together, leaving the background fixed.

## What the calculation assumes

- [Hyung, Jacobsen and Loeb, Tables 2 and 3](https://arxiv.org/pdf/2612.19344) list the isotope results and concentrations in opposite sample orders. We matched names. Each isotope can vary independently within its reported interval. S10 has three runs, IS17M-15 one. The intervals carry no joint confidence level.
- [Charlier et al., Table S4, note 7](https://isotoparium.org/s/26_CharlierTissot_2021_Science_Advances.pdf) gives concentrations for material dissolved in each chemical step. The calculation uses Sr in µg/g of that material. The total nanograms in an aliquot serve a different purpose. Of 46 rows, two are repeat measurements. The main calculation uses VUW for those pairs, with Bremen as a check.
- The model allows any nonnegative mixture, an Sr-free filler and a background with μ⁸⁴Sr from −300 to +300 ppm and ⁸⁷Sr/⁸⁶Sr from 0.6990 to 0.7300. Both isotope coordinates share the same ⁸⁶Sr weights. The program treats normalized ratios as linear mixing coordinates and accounts for the isotope composition when converting between Sr mass and moles of ⁸⁶Sr.

The [reported output](reported-output.txt) includes feasible recipes at enlarged masses and numerical dual bounds for this linear model. A recipe at **one gram or less** satisfying either target under the stated assumptions would overturn the two-target claim.

## What could change the conclusion?

A chemical separation can average together grains with very different compositions. [Marquez et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13418732/) separated fluorides and refractory residues. A richer carrier hidden within a fraction or chemical concentration during melting could evade this model. The Hank measurement itself has a reported blank contribution of 24.82%. Reweighing individual samples and measuring both the isotopes and Sr content on matched splits would directly test the inputs. The calculation leaves the spherules’ origin open and provides no independent link to an interstellar object.

Two limits on the auxiliary results matter. The source paper gives 1,311 ppm for session three in its text and 1,317 ppm in its figure and Table 2. The script follows the text for a sensitivity case only. The nonlinear optimization uses just Hank and the background and returns the solver value without checking convergence. We draw no general nonlinear bound from it.

## Reproduction files

Use Python 3.10 or later with NumPy and SciPy in this directory. The supplied [input](SR04.txt) was rebuilt from the two PDFs and compared byte for byte. Gemini used the supplied table and could not retrieve the full supplement directly. To repeat the extraction, save the two linked PDFs as sr.pdf and cai.pdf in a separate directory, then run `pdftotext -layout sr.pdf sr.txt` and `pdftotext -layout cai.pdf cai.txt`. Run [rebuild.py](rebuild.py) there and compare the resulting SR04.txt with this copy.

## Verification status

The [script](verify.py) matches the byte count and SHA-256 in the delivery. The [output](reported-output.txt) is an extract from Gemini’s report. Independent numerical replication is pending.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

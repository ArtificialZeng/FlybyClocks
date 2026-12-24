# A testable prediction for doubly deuterated water in 3I/ATLAS

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md) · [Python](verify.py) · [Reported output / 日志](reported-output.txt) · [SHA-256](SHA256SUMS)

**A common-ice model predicts at least about 3.21 D₂O molecules per 100 HDO molecules.** This is a conditional prediction for the interstellar comet. The cited JWST observations constrain singly deuterated water and methane. They do **not** measure this D₂O/HDO ratio.

The strongest limitation is spatial sampling. The water and methane analyses used different apertures on the same observing date. An upper limit below 1% in a matched extraction would challenge the joint model only if the two input intervals and the assumptions about the sampled ice still hold.

## From the reported spectra to the test

| Input | Allowed range | Source |
|---|---:|---|
| HDO / (2 H₂O) | 0.0083–0.0110 | [Water measurement, Table 1](https://arxiv.org/abs/2603.06911v1) and the updated value cited by [Roth et al.](https://arxiv.org/abs/2603.20445v3) |
| CH₃D / (4 CH₄) | 0.0271–0.0395 | [Methane analysis, v3](https://arxiv.org/abs/2603.20445v3) |

The water interval spans two versions of an estimate, each extended by two reported errors. They are not independent measurements. The methane interval uses the same tolerance. [ALMA observations](https://arxiv.org/abs/2603.07026v2) provide separate evidence on water enrichment.

In each ice layer, every hydrogen site in both molecules independently takes deuterium with the same probability p, between 0 and 0.20. Each layer has a water weight w counting all isotopic forms. Its methane weight is proportional to w times a factor r between 1 and 4. The fourfold ceiling is a chosen stress test, not a measured property of the comet. Add molecule counts across layers before taking ratios.

## A check that covers continuous mixtures

The original test required a feasible mixture and a lower bound strictly above 1%. A simple certificate in the [program](verify.py) gives **2.5%**. The two input constraints imply that the water-weighted averages of a and b below are nonpositive.

$$
a=p(1-p)-0.011(1-p)^2,\qquad
b=r\left[0.0271(1-p)^4-p(1-p)^3\right].
$$

$$
P(p,r)=p^2-0.025\cdot2p(1-p)+\tfrac{3}{20}a+\tfrac{13}{200}b.
$$

The [reported log](reported-output.txt) gives positive Bernstein coefficients for P at r = 1 and 4 on both sides of p = 0.06, up to 0.20. Since P is affine in r, positivity extends between the endpoints. Taking the weighted average leaves D₂O above 0.025 times HDO. A tighter reported certificate gives 0.032118514. A near-matching two-layer example places 81.036% of the water at p = 0 and r = 1, with the balance at p near 0.06036 and r = 4.

**The prediction can fail.** Let the methane contrast reach 13.3268 and the program reports a two-layer example just below 1%. Different isotope chemistry between species or selective outgassing could also invalidate the shared probabilities. A matched-aperture extraction of water and methane is the most useful next check.

Gemini App supplied the program and log. The program’s SHA-256 matches the report. The numerical results and certificate await independent verification. Run `python3 verify.py` with Python 3.9 or later and its standard library. The random mixture search is a diagnostic. The bound relies on the continuous check above.

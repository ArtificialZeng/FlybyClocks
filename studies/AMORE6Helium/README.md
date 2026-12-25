# How much stellar helium could hide in AMORE6-B?

[简体中文](README.zh-CN.md) · [Astronomy index](../../README.md) · [Chart data](comparison.csv) · [Reported output](reported-output.txt)

**Two stellar explosion models determine whether the carbon and oxygen constraints rule out a 0.005 increase in helium mass fraction.** Allowing either model leaves room for that increase. Removing both lowers the largest reported increase to 0.001695 or 0.002338, depending on the oxygen estimate. This result is conditional on the 62 printed yield columns tested and equal retention of all elements within each explosion.

[Curti et al., p. 14](https://arxiv.org/pdf/2611.31355v1#page=14) describe a future measurement of the helium mass fraction, Y, with a precision of about 0.005 as a way to test primordial helium in this distant galaxy. The current estimate, 0.226 with errors of +0.022 and −0.024, has much larger uncertainty. We ask whether stellar ejecta could shift Y by that target amount while satisfying the adopted O/H and C/O constraints alone.

**Could the preferred stellar population supply those two models?** The fiducial population in [Curti et al., p. 24](https://arxiv.org/pdf/2611.31355v1#page=24) spans 50–500 solar masses. It supplies metals through pair-instability supernovae and excludes both 35-solar-mass progenitors. Applying these counterexamples to the galaxy would require another source of enrichment, such as an earlier population extending to lower stellar masses. The test here does not model enrichment by the fiducial population alone.

The [companion carbon study](../AMORE6Carbon/README.md) tests whether 36 pair-instability supernova models alone can reproduce the provisional C/O ratio.

![The maximum helium increment exceeds 0.005 if either 35-solar-mass no-mixing model remains. Excluding both moves the limit below 0.005 for both oxygen ranges.](bounds.svg)

## What changes the answer?

In [Table 12](https://arxiv.org/pdf/0803.3161v1#page=29) and [Table 14](https://arxiv.org/pdf/0803.3161v1#page=33) of Heger & Woosley, the 35-solar-mass models eject more than eight solar masses of helium-4 apiece and less than a billionth of a solar mass of oxygen-16. Such material can add helium while other explosions supply most of the oxygen. The tables differ in their prescription for initiating the explosion. Both omit internal mixing in the explosion model. The subsequent mixing of ejecta with gas is uniform in our test.

| Quantity | A · line calibrations | B · spectrum fit |
| --- | ---: | ---: |
| Allowed 12 + log₁₀(O/H) | 5.28–6.32 | 6.22–6.46 |
| Largest ΔY, all 62 columns | 0.145263 | 0.145323 |
| Largest ΔY, excluding both 35-solar-mass entries above | 0.001695 | 0.002338 |
| Minimum initial stellar mass per unit final gas mass for ΔY ≥ 0.005, all columns | 0.05262 | 0.05172 |

**The maxima are deliberately extreme.** Both solutions contain no unprocessed primordial gas. They describe the limits of the allowed mixtures, far from the measured central Y. More relevant to the precision target are the low-nitrogen examples in [output section 5](reported-output.txt). Both reach ΔY = 0.005 with about 96.45% of the final mass still in primordial gas. The minimum stellar masses in the table come from a separate optimization.

## Test and limitations

We required the maximum ΔY to stay strictly below 0.005 in both ranges. Each uses −0.55 ≤ log₁₀(C/O) ≤ +0.40, with abundance ratios by number. These are alternative rectangular tests based on [Curti et al.](https://arxiv.org/abs/2611.31355v1), not joint confidence regions. The C IV signal is tentative. The measured helium fraction was deliberately left out of the constraints.

The model mixes arbitrary nonnegative amounts of primordial gas (Y₀ = 0.2487) and ejecta. It normalizes the final mass to one, counts nuclei by dividing each isotope mass by its mass number, and maximizes ΔY = Y − Y₀. The [program](verify_amore6b_helium.py) reports feasible mixtures, upper bounds, a second solution by enumeration and tests with individual columns and tables removed. The many printed digits describe solver precision. The input yields have limited precision.

The conclusion depends on the stellar models and retention assumptions. With only the 44 standard-mixing columns, the reported threshold becomes reachable again if heavy elements are preferentially lost. With hydrogen and helium retained, the largest common retained fraction of heavier elements compatible with the threshold was 0.339 in A and 0.467 in B. We have no measurement of that fraction in AMORE6-B.

The model allows fractional contributions and has no age, population, gas budget or feedback constraint. It assigns no likelihood to an enrichment history. An independent test needs other explosion grids, a realistic distribution of initial stellar masses and constraints on the gas that could retain the ejecta. This calculation cannot establish actual contamination or a discrepancy in primordial helium.

## Inspect the evidence

Run `python3 verify_amore6b_helium.py` from this directory with Python 3.12. The script uses the standard library and [yields.dat](yields.dat). The final column sums all 84 tabulated isotope masses. The other yield columns retain the listed hydrogen, helium, carbon, nitrogen and oxygen isotopes. Masses are in solar units.

To reconstruct the input in a scratch directory, download the [Heger & Woosley v1 PDF](https://arxiv.org/pdf/0803.3161v1) as `yields.pdf` and copy [extract_yields.py](extract_yields.py) there. Use Poppler's layout-preserving text extraction.

```sh
pdftotext -layout yields.pdf yields.txt
python3 extract_yields.py
```

The extraction uses the printed columns of Tables 7–14 only. PDF SHA-256 is `cb8e44a45117903dce456dc5fa865e785f33561f1e50837c610d2b6e3d1aeae2`. The output should match the supplied 7,305-byte table. [Package checksums](SHA256SUMS)

Gemini analysed the extracted input. We inspected both critical printed columns, rebuilt the input byte for byte and verified the delivered program digest. The [reported output](reported-output.txt) has normalized indentation. The numerical analysis awaits independent replication.

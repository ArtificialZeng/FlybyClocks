# Can a hypothetical moon hide in all twelve transit windows?

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**Gemini found narrow ranges of orbital periods and phases where a hypothetical moon adds no shadow in twelve modeled transit windows.** The most direct example is near a planet-to-moon period ratio of eight. This is a geometric possibility. No moon has been detected.

[Our previous study](../ExomoonGeometry/README.md) used the wrong Hill scaling in the main search. Here the planet period divided by the moon period is r. For a negligible-mass satellite and a circular planet orbit, the corrected relation is `a_m/R_H = (3/r²)^(1/3)`. The search allows 3.4 to 7.52 planetary radii, with the Hill radius fixed at 18.8 planetary radii.

## Three different tests

| Question | Reported outcome | Limit of the evidence |
|---|---|---|
| Can an orbit hide a moon of 0.15 Earth radii? | Near r = 7.99996153 and phase 0.00458832 radians, both numerical lower bounds on the margin are positive for a rectangle with half-widths 0.00005 and 0.002 radians. | This model uses a coplanar prograde orbit and continuous windows extending 90 minutes each side of transit. The moon must miss the star or fit inside the projected planet whenever it overlaps the star. |
| Does the same geometry also pass the extra phase test? | The search reports no qualifying example with Rayleigh Z₁ ≤ 1. | The hard threshold belongs to this project. The paper uses a continuous penalty. Some strip classifications and the final failure label are hard-coded in the program, so the printed labels cannot establish global exclusion. |
| Do the shadow alignments survive perturbations? | Two initially circular examples pass only one of twelve visits each. Tuned periodic examples near ratios 7.5 and 8 pass twelve out of twelve in the numerical integration. | A third periodic example near 7 exceeds the radius limit. These runs cover 21 planet orbits. Long-term stability remains open. |

The report counts 23 candidate rectangles that pass two numerical bounds and estimates a blind fraction of 0.000437% under a uniform prior in r and phase. The code uses floating-point arithmetic, numerical searches and finite sampling. We treat that count and prior weight as model estimates. A complete global proof and a measured detection probability would require additional work.

## How to challenge the result

The timestamps in [the program](verify.py) use the twelve observations described in the [JWST analysis](https://arxiv.org/abs/2609.05301) and [transit timing study](https://arxiv.org/abs/2609.05312). See also the [system discovery](https://arxiv.org/abs/2209.02831) and [satellite stability calculations](https://arxiv.org/abs/2005.06521).

An independent team can bound every point in the example rectangle with outward-rounded intervals, vary the measured transit times, and inject the corresponding model into the actual JWST GO 7073 exposure sequence. A single exposed configuration invalidates that rectangle. Disproving the existence claim would require ruling out every qualifying rectangle. The published statistical upper limit remains a separate question.

Use Python 3, NumPy and SciPy. The delivered program includes the timing inputs. The desktop report renderer crashed, so the same Gemini conversation supplied a plain-text export. The embedded plot and one unresolved reference were unavailable. Only the script and reported output are archived here.

## Verification status

The [script](verify.py) matches the byte count and SHA-256 in the delivery. The [output](reported-output.txt) is an extract from Gemini’s report. Independent numerical replication is pending.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

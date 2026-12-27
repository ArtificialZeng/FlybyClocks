# How many late X-ray photons would challenge a steady source?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**Pre-observation calculation only. We have no photon count from Chandra ObsID 33685.** The [frozen protocol](https://github.com/ArtificialZeng/FlybyClocks/blob/b07f29b541c8f4772b9772d1234a8cb2185577fb/studies/Chandra33685/README.md) asks whether a steady source at the adopted GRB 251214B optical position supplies at least half the early net X-ray signal. Under its fixed-position assumptions, Gemini reports that a late count of zero, one or two would cross the 1% rejection threshold. A count of three would miss it.

| Hypothetical gross late count | Reported upper bound on worst-case p | Meets 1% rule? |
| ---: | ---: | --- |
| 0 | 0.001286451 | Yes |
| 1 | 0.003272803 | Yes |
| 2 | 0.007813292 | Yes |
| 3 | 0.015947400 | No |

The original test required both 0 and 1 to qualify. The 2 and 3 rows show the neighboring cases. Keep the original protocol unchanged. These probabilities refer to hypothetical observations under a model. They do not give the probability that the bursts were lensed.

## Conditions to establish first

- Verify the original 25″ Swift aperture center within 1″ of the frozen optical center (330.210578°, −9.162950°). The adopted early count is five and its background expectation is at most 0.75. An adjacent aperture with six events is a separate measurement.
- Establish that the expected late-to-early source count ratio for a steady source is at least ten, including instrumental response, exposure, spectrum and aperture losses. Do not infer this from observing duration alone.
- Use gross event counts inside 3″ in the 0.5–7.0 keV band over all good times. Missing data or a missing catalog entry cannot be counted as zero.

## Why selection matters

The design uses independent Poisson counts with means s + b and Rfs + d. Here s is the early source expectation, b its background, f the steady fraction, R the response ratio and d any nonnegative late background or fading signal. The protocol ranks count pairs by a binomial tail and takes the worst probability of an equally or more extreme result over the null parameters. The early count itself is uncertain.

If targets were selected because the early count reached four or more, the conditional calculation for a late count of one can reach **0.1524**. This hypothetical selection rule defeats the nominal 1% conclusion. Establish how the position and target were chosen before applying the table. The calculation does not resolve selection effects across a wider search.

[Original observations and limitations](../Chandra33685/README.md) · [Separate optical lens test](../BurstLensJoint/README.md). One missing space in the table header format on line 526 was restored after export. The resulting 23,914-byte script matches the digest supplied with the report.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

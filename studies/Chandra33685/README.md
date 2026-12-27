# A counting rule for Chandra ObsID 33685

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**Protocol v1 · 27 December 2026 · Awaiting observations.** The [Chandra DDT table, sequence 202016](https://cxc.cfa.harvard.edu/DDT/DDTobs_info.html#202016) listed a 10 ks ACIS-S observation for 30 December 2026 at 14:55 UTC. Schedules can change. We have used no counts from this observation. The first merge of this file fixes the rule. Record the eventual data and any changes separately.

## Question

How much of the early X-ray signal near GRB 251115A could come from a steady source at the optical afterglow position of GRB 251214B? A late observation can constrain that component. A fading source could have other explanations, so even a stringent limit would leave the lensing hypothesis open.

## Inputs and extraction

- **Swift**. Adopt X = 5 photons and expected background 0.50 in the 25″ aperture, 0.3–10 keV, observation 00021874001. See the [joint analysis](https://github.com/guillochon/grb251115a-251214b/blob/main/paper/main.tex) under “Swift-XRT Aperture and Vignetting Analysis”, source blob `f668786dd9b53e8827a51f101fc2a4d6ea5f5080`. Verify that the early aperture center agrees within 1″ with the position below. The [GCN 42733](https://gcn.nasa.gov/circulars/42733) source center about 11″ away yields six events in an overlapping aperture. Do not combine counts or choose the more favorable center.
- **Chandra**. Use only ObsID 33685 and its standard science event list over all good times. Count events C in the inclusive 0.5–7.0 keV band within 3″ of ICRS (330.210578°, −9.162950°), the VLT southwest position in [Table 2 of the discovery report](https://skydex.org/grb-251115a-251214b-lensed). Keep the center and time window fixed. Use gross counts without background subtraction. Missing data or a catalog nondetection does not imply C = 0.
- **Calibration**. R is the expected Chandra-to-Swift source count ratio for the same steady component. Include spectrum, absorption, exposure, both instruments' responses, off-axis sensitivity, astrometry and aperture losses. The design assumes R ≥ 10. The exposure ratio alone does not establish this bound. A displaced source is outside the primary model.

## Frozen test

Use independent Poisson variables with means s + b and Rfs + d. Here s ≥ 0 is the early net source expectation, b ∈ [0, 0.75] is its background, f ∈ [0, 1] is the steady fraction of s, and d ≥ 0 includes late background and any residual emission. The background interval is a design assumption. Test f ≥ 0.5 with R ≥ 10.

1. For a count pair (x,c), rank outcomes by the upper tail T(x,c) of a binomial variable with x+c trials and success probability 1/6 at x, inclusive. Use T(0,0) = 1.
2. Compute the supremum of P[T(X,C) ≤ T(5,c)] across the complete null parameter space above. The binomial tail sets the ordering only. Include ties and bound numerical truncation and optimization error.
3. Reject at level 0.01 only if the upper bound is at most 0.01. The design conjecture is that this holds for both c = 0 and c = 1. A lower bound above 0.01 for either refutes it. A bound that straddles the cutoff leaves the calculation unresolved.

**Two checks remain separate.** First, establish whether this rule has the proposed operating characteristics. Second, apply it only after verifying the position, background bound, coverage and response bound. If any assumption cannot be supported, report the observed count with the calibration gap and leave the physical inference unresolved.

The early Swift data and the candidate were known when this rule was chosen. The fixed-position calculation offers no global significance for the search. Report illustrative selection mechanisms X ≥ 4 and X ≥ 5 separately, along with response and background sensitivity. Never substitute a more favorable variant. For external review retain the event-file identifier and digest, time intervals, extraction command, calibration versions, response assumptions, count and decision.

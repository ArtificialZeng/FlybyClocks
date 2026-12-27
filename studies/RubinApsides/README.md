# Four Rubin orbits and a prediction that changes sign

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**The 126° prediction loses to a uniform circle with all four objects. It wins narrowly when only two objects with perihelia beyond 40 AU remain.** One object, 2026 BT17, supplies the positive contribution that flips this comparison. The four-object sample cannot settle the existence of Planet Nine.

We asked whether two old directions would score below uniform for both a four-object sample and its high-perihelion subset. One positive result was enough to reject that joint prediction. Both directions and the cut were set before this analysis, after the orbits were public.

| Objects | 67° | 126° | 126° at fixed observing position |
| --- | ---: | ---: | ---: |
| All four | −2.3313 | −1.7273 | −0.4865 |
| Perihelion at least 40 AU | −1.0234 | **+0.2406** | **+0.2704** |

Values are reported natural log likelihood ratios. The first two columns compare with a uniform angle. The last compares two radial branches at the same observing position with equal branch weights as the reference. Only selection effects shared by the branches cancel.

## Which objects change the result?

| Object and provisional orbit | Perihelion (AU) | Longitude of perihelion | Contribution at 126° |
| --- | ---: | ---: | ---: |
| [2025 LJ2](https://skydex.org/three-rubin-etno-highi-kbo-decam-recoveries) | 36.40 | 344.57° | −1.018 |
| [2026 EH143](https://skydex.org/three-rubin-etno-highi-kbo-decam-recoveries) | 34.09 | 261.57° | −0.950 |
| [2026 BT17](https://zenodo.org/records/25167264) | 42.24 | 132.42° | +0.758 |
| [2026 HZ21](https://zenodo.org/records/25186572) | 46.86 | 232.34° | −0.517 |

We kept the four orbits with barycentric semimajor axes above 160 AU in three selected archival reports. A fifth object, 2026 EV140, has a semimajor axis of about 45 AU. The objects in our [earlier test](../ApsidalBranches/README.md) are excluded. The four included here are a convenience sample with no demonstrated match to the original dynamical stability cuts or a complete survey selection function.

[Siraj, Chyba and Tremaine](https://arxiv.org/abs/2604.25990v1) motivate two distinct estimates, a circular mean of 67° and a conditional estimate of 126°. At unit concentration, the first two columns sum cos(ϖ − μ) − log I₀(1) over objects. The last column pairs ϖ with ϖ + 2ν, using the true anomaly ν near the earliest listed Rubin observation as a proxy. The epoch for 2026 BT17 is inferred. The reported signs persist for a one-year change in that epoch.

An independent check should fix eligibility before viewing the angles, include all qualifying discoveries and measure recovery rates for both branches. The code also explores hypothetical selection and sequential rules. This retrospective sample supports no prospective significance claim.

## Verification status

Gemini supplied the [Python verifier](verify.py) and [reported output](reported-output.txt). We checked the input records against the frozen task and the source bytes against the reported digest. The code parses. Independent execution and external scientific review are pending. From this directory, run `python3 verify.py` with Python 3.11 or later. Only the Python standard library is needed. [File checksums](SHA256SUMS) cover this directory.

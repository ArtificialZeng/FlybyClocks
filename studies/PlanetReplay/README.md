# Planet Replay

[简体中文](README.zh-CN.md) · [Open the offline report](PlanetReplay.html) · [Scores by planet](replay.csv) · [Check the 11 mixed rows](splits.csv)

A radius lookup came within 10% of all 50 old formula masses. Against later papers for **the same planets**, only **5 of 50** estimates were within 10%. The input radii and all predictions stayed fixed. The reference values changed.

This is a test of a catalogue workflow we constructed. It makes no claim about any published model, the accuracy of all exoplanet masses, or mistakes in the papers. Dates refer to catalogue records and paper publication months. Measurements, preprints and data could have circulated earlier.

## What an apparently perfect score measures

The [NASA Exoplanet Archive describes its calculations](https://exoplanetarchive.ipac.caltech.edu/docs/pscp_calc.html) for the Planetary Systems Composite Parameters table. In a December 21, 2026 UTC download, 6,212 of 6,488 planets had positive mass and radius entries with both limit flags zero. Of those pairs, 3,037 had calculated masses, 1,557 had calculated radii and 1,618 had neither calculation flag. This last group includes some minimum masses. Filtering on complete rows alone leaves a formula in 74% of pairs.

We held a planet's old radius fixed. From the same old export, we selected nine nearest neighbours by absolute log-radius distance, including ties, with formula masses and a different host name. Their median mass was our estimate. Success means absolute error divided by the relevant reference value is at most the stated threshold. No current radius or later mass enters the lookup.

| Check | Planets | Within 10% of old mass | Within 10% of later mass |
|---|---:|---:|---:|
| November 2022 | 50 | 50 | 5 |
| Remove all test hosts and exact radius matches from the pool | 50 | 50 | 5 |
| Radius changed by at most 5% | 30 | 30 | 3 |
| Later mass belongs to the PS default solution | 34 | 34 | 5 |
| Remove Ofir et al. 2025 | 40 | 40 | 5 |
| Remove all planets flagged in the join audit | 47 | 47 | 5 |
| April 2023 export | 54 | 54 | 6 |

At 20% tolerance the first row becomes 50 and 12. At 50% it becomes 50 and 27. The second vintage shares 46 planets with the first. These are exploratory, overlapping checks. See [controls](controls.csv), [neighbour counts](replay_summary.csv) and [individual estimates](replay.csv).

## Which planets qualified?

The [November 2022 copy](https://github.com/Apechs-F/Apechs-F.github.io/blob/8ad0b6b3822e1800a0678351c8a69fbd27c2956a/PSCompPars_2022.11.30_22.37.05.csv) contains 2,800 entries marked M-R relationship. Of those, 2,662 retained the label, 65 had a non-limit Mass estimate in the new table, 45 had an upper limit, 15 other provenance and 13 no exact name match. The [April 2023 file](https://github.com/andr-line/zinzins-d-espace/blob/02bcc8d6d44ec0bb246175f733eef1bf187a6c9f/ExoPlanet/PSCompPars_2023.04.30_00.04.35.csv) is a second historical copy. Both are third-party archives. The first includes its export date in a comment and the second is dated by filename and commit.

For each current point or upper limit we required a unique matching Planetary Systems (PS) row by planet, reference, mass, provenance, errors and limit flag. For inclusion in the score we then required a point estimate from a later month, no PS mass row with a missing or earlier date through the old export month and an orbital period within 1% of the old value. Fifty planets at 39 stars passed. Other papers or aliases may be absent from today's table. This is a selected group with follow-up information and no random sampling. Some estimates rely on model choices or on shared data.

Separately, 19 of the 50 old **catalogue** masses differ from later central values by more than a factor of two. For 12 of 49 with two reported errors, the reported range remains entirely beyond that threshold. Removing Ofir et al. leaves 11 of 40 central values beyond it. These counts concern old catalogue values, not lookup errors. [Ofir et al.](https://doi.org/10.3847/1538-3881/ad91a7) discuss multiple solutions for Kepler-281. A single central value can obscure this ambiguity. Upper limits are never scored as exact masses.

## When a citation does not identify a solution

Group non-calculated composite values by exact planet and reference link. We tested ten fields and their limit flags, requiring at least two fields per group. They cover mass, density, radius, period, eccentricity, semi-major axis, inclination, impact parameter, transit depth and transit duration. All 10,060 groups had a match for each field separately. Of 237 groups with multiple PS rows, 11 had no row matching all the chosen values. Nine involved mass and density, one mass and inclination, one mass and semi-major axis. For [GJ 463 b](https://exoplanetarchive.ipac.caltech.edu/overview/GJ%20463), the two Sozzetti rows pair 3.4 Jupiter masses with 27 degrees and 3.6 with 152 degrees. The snapshot pairs 3.4 with 152. In the downloads, masses are in Earth units.

The archive explains that composite entries can combine sources. For joint modelling, choose a coherent [PS parameter solution](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) and retain flags, errors and alternate solutions. The audit checks exact entries, without interpreting measurement uncertainties as evidence for or against physical consistency.

## Reproduce offline

Use Python 3.10 or later with the standard library. Run in this folder.

```sh
python3 groups.py
python3 follow.py
python3 replay.py
python3 controls.py
python3 verify.py
python3 render.py
```

[Input URLs and SHA-256](inputs.csv) identify two historical exports and four NASA TAP queries. Frozen extracts are included in catalogs.csv.gz, papers.csv.gz, ps.csv.gz and pscomppars.csv.gz. The first two retain the fields used for the follow-up checks. The last two contain the ten-field audit extracts. The current NASA endpoints are live and may change row order or content. To rebuild from the six original matching files, save them under the names in inputs.csv with a .csv extension, run python3 extract.py and python3 groups.py --raw, then repeat the sequence and run python3 verify.py --raw. Verification uses a separate SQL join and a radius-ratio calculation. The two downloads agree on mass, radius, density, references and limits.

Data credit goes to the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/acknowledge.html), operated by Caltech under contract with NASA through the Exoplanet Exploration Program. Report and analysis are independent.

## A fixed test for the next release

[Local baseline](future.csv) covers 3,037 formula entries at 2,374 hosts, with their old periods, radii, catalogue masses and nine-neighbour estimates. None has a mass entry in the December PS extract under the same name. This is a local snapshot without independent timestamping or registration. There are no future outcomes yet.

Rebuild with python3 freeze.py. The intended check uses the first complete December 2027 PS snapshot available for comparison. Use a full PS CSV with pl_name, pl_bmasse, pl_bmasselim, pl_bmassprov, pl_pubdate, pl_orbper, pl_refname and default_flag. Run python3 score_later.py later.csv > scores.csv in this directory. Count the fraction within 10% of the uniquely matched default Mass point estimate with a publication month after December 2026, exact name and period change at most 1%. Report coverage out of 3,037 and all excluded counts. Do not count upper limits or unmatched rows as successes. The default-solution restriction is stricter than the retrospective screen.

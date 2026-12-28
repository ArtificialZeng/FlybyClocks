# FlybyClocks · Sky geometry and astronomical records

[English](README.md) · [简体中文](README.zh-CN.md) · [AI4Science](https://github.com/ArtificialZeng/ArtificialZeng/blob/main/README.md) · [Fireball study](studies/glm/README.en.md) · [Asteroid flybys](#flybys) · [Reproduce the flyby study](#reproduce)

## Public data notes

**4 studies · 6 records** · [Research index](https://github.com/ArtificialZeng/ArtificialZeng/blob/main/research/README.md#field-flybyclocks)

| Study | One reported finding | Records |
|---|---|---|
| [Earth’s rotation and the length of a day](studies/RotationAndTime/README.md) | During the first ten months of 2026, 238 of 304 days were longer than 86,400 seconds. In the same months of the previous three years shorter days were more common. | [159](studies/RotationAndTime/README.md#r159) |
| [What mass estimates can establish](studies/MassEvidence/README.md) | The largest median remnant mass in Table 4 of the GWTC-6.0 O4c observations is 124 times the mass of the Sun. Its 90% credible interval extends down to 98. A second event has a lower median of 115 solar masses, but its entire interval lies above 100. | [186](studies/MassEvidence/README.md#r186) · [195](studies/MassEvidence/README.md#r195) |
| [What follow-up observations changed for Gaia candidates](studies/StellarFollowup/README.md) | Of 151 systems on an initial Gaia DR3 list, 35 had estimated minimum companion masses of at least five times the Sun’s mass. None of those 35 systems was listed as having a confirmed compact companion in the follow-up table. | [200](studies/StellarFollowup/README.md#r200) · [201](studies/StellarFollowup/README.md#r201) |
| [Supernova selection and the Hubble tension](studies/SupernovaSelection/README.md) | A December 2026 preprint by Alessandro Melchiorri tested all 111,930 ways of removing four of the 42 supernovae used to calibrate a local estimate of the universe’s expansion rate. | [196](studies/SupernovaSelection/README.md#r196) |

Gemini (Carbon, High) analysed public sources for these notes. The figures have not been independently recalculated for publication. Some records revisit the same data or report results from the cited authors.

## What the observations can establish

[What could lead reveal about DESI 1917?](studies/DESI1917Lead/README.md) · A strontium correction changes what a future lead limit could exclude for seven zero-metallicity models. The present limit is too loose.

[Testing hidden stars near UCAC2 9255556 with 23 measured spectra](studies/CompanionSpectra/README.md) · Keeping each star in one position across three channels yields a reported model floor of about 0.130° after fitting drift. Observational sensitivity remains open.

[Can calibration drift hide a companion to UCAC2 9255556?](studies/CompanionDrift/README.md) · The modeled signal stays above 0.203° after removing constant offsets. With linear drift and different emitting positions at each wavelength, one example falls to 0.0973°.

[A search for hidden stars around UCAC2 9255556](studies/CompanionClosure/README.md) · For light confined within 0.30 mas, the modeled three-time, three-wavelength design yields at least one closure phase of about 0.31° or more. A single visit at transit can miss it.

[Did image A of AT 2026anfn fade?](studies/ImageAFading/README.md) · Under a static lens and thermal spectra, the primary measurement requires a loss of at least 13% of the original region’s F150W light. With a larger aperture, the same region could have stayed equally bright.

[Replaying Earth’s fastest months](studies/RotationRecords/README.md) · Through January 1, 2030, midnight UT1−UTC peaks at +0.311 s when calendar months and lengths match. Matching only length gives +1.007 s. Both scenarios replay historical data.

[ELQUI13 from just six nights](studies/Elqui13SixNights/README.md) · A fit to 17 positions oscillates ahead of Jupiter. One crossing example fails the fit. Other solutions remain possible.

[ELQUI13 and Jupiter](studies/Elqui13Libration/README.md) · If the linkage holds, 13 simulated paths oscillate near 60° ahead of Jupiter. The exported script has a digest mismatch. Classification is provisional.

[A host redshift test for two bursts](studies/BurstHostRedshift/README.md) · Two 50 mas disks around the adopted positions imply a ceiling near 1.669 for the specified isothermal family with a fixed center. Current astrometry is less precise.

[A joint lens example](studies/BurstLensJoint/README.md) · A model fits both the delay and brightness order. A common origin remains unconfirmed.

[Chandra count thresholds](studies/ChandraCountBounds/README.md) · The conditional test is ready for comparison. Observations and calibration are pending.

[A position test for two gamma-ray bursts](studies/BurstLensGeometry/README.md) · If future positions stay within 10 mas of the adopted vectors, the specified isothermal family falls short of the delay. Current uncertainties are larger.

[Four Rubin orbits](studies/RubinApsides/README.md) · The 126° prediction changes sign for the two highest perihelia. Sample selection remains open.

[Pending observation · Chandra 33685](studies/Chandra33685/README.md) · A rule for using late counts to constrain steady emission near a candidate pair of lensed bursts.

[The South Atlantic fireball and solar escape](studies/FireballEscape/README.md) · For one model, the reference frame changes the estimated angular threshold from 9.54 to 10.51 µrad. The origin remains open.

[Two orbits at each discovery position](studies/ApsidalBranches/README.md) · The old clustering direction favors the reflected orbit for all four objects in a planar model. Motion-dependent selection remains open.

[Two orbital predictions on four new objects](studies/ApsidalPrediction/README.md) · Both fixed directions score below a uniform circle. This retrospective check leaves survey selection unresolved.

[The April fireball seen from two satellites](studies/FireballPointing/README.md) · Aligning one track to a fixed reference takes at least 179 µrad in this model. Sharing the error changes the conclusion.

[A shared error in 21 galaxy ages](studies/GalaxyAgeCalibration/README.md) · The reconstruction recovers a median of 2.58 billion years and misses the published 4.7σ. Both reconstructed scores remain above 3σ with a shared 0.10 dex error.

[Do the quasar catalogues agree?](studies/QuasarDipoleDirections/README.md) · After subtracting the expected motion signal, the two baseline directions are 151.58° apart. The calculation uses central estimates only.

[Which JWST galaxy looks too old?](studies/GalaxyAgeCeilings/README.md) · Two fits to the same 21 targets each put one age interval above a generous baryon ceiling. They flag different galaxies.

[Can changing host weights close the Hubble gap?](studies/HostWeightLimits/README.md) · **Preliminary.** With calibration fixed and host multipliers within a factor of four, the reported minimum for 35 supernovae is 69.58 km/s/Mpc. The code transcription remains unverified.

[A straight-line test for K2-18 b](studies/K218bSpectralShape/README.md) · **Preliminary.** In one JWST transit, all three reductions retained curvature after any adjacent pair of channels was dropped. The shape alone cannot identify a molecule.

[How sensitive is the 2024 YR4 lunar exclusion to shared bias?](studies/YR4CommonBias/README.md) · In a fixed linear model, a shared 50 milliarcsecond offset moves the target coordinate by at most **2,036.47 km** against a nominal gap of 20,110 km.

[What can the DESI joint distance region exclude?](studies/DESIJointRegion/README.md) · The reported 95% joint region contains a never-accelerating flat expansion history **in all seven tests**. This limits what this particular region can exclude.

## Carbon sources in AMORE6-B

[Can pair-instability supernovae supply all the carbon?](studies/AMORE6Carbon/README.md) · No mixture of 36 models reaches the provisional C/O floor if each explosion retains carbon and oxygen equally. The C IV signal remains tentative.

## Primordial helium in AMORE6-B

[How much stellar helium could hide in this oxygen-poor galaxy?](studies/AMORE6Helium/README.md) · Two 35-solar-mass entries in a 62-column grid determine whether a helium increase of 0.005 is allowed. The fiducial stellar population excludes both progenitors. Actual enrichment remains unknown.

## How much material would the strontium require?

[Can the proposed mixture fit into a gram of seafloor spherule?](studies/StrontiumMassBudget/README.md) · The reported minimum masses for two one-gram targets are **6.69 g and 15.45 g** under the measured fraction averages. More concentrated grains could change this result.

## Strontium in two Pacific seafloor spherules

[How much sorting would let Allende material match two seafloor spherules?](studies/SpheruleStrontium/README.md) · The reported minimum contrasts in retention are 73-fold and 87-fold for this set of 44 fractions. The origin of the spherules remains unknown.

## DESI velocity injection across three catalogs

[Can redshift grouping hide an injected velocity even when every object stays in the catalog?](studies/RedshiftShells/README.md) · The reported response is near one for fixed groups and below 0.0012 in magnitude after regrouping, even when every object is retained.

## LP 890-9 c with the corrected Hill scale

[Can a hypothetical moon hide in all twelve transit windows?](studies/ExomoonWindows/README.md) · The model gives small regions of geometric overlap. Phase clustering and three-body evolution impose separate tests.

## DESI bright galaxies

[Can a redshift fit recover a known velocity after the bins change?](studies/RedshiftRecovery/README.md) · The reported response changes from 1.0000 to 0.000048 in a controlled injection test. Independent replication is pending.

## LP 890-9 c transit geometry

[A correction to our search for hidden moons in twelve JWST transits](studies/ExomoonGeometry/README.md) · A Hill-radius scaling error in our question leaves the physical conclusion open. The original model and its limitations are archived.

## Radio observations of GJ 725A

[How 366 observing sessions could miss a repeating radio window](studies/GJ725Timing/README.md) · Four candidate orbits can take almost exactly 45 sidereal days. A fixed hour at transit can miss every full hour of emission in a 2027 timing model.

## Gaia alert forecasts

[Did a pre-release list pick out measurable microlensing events?](studies/GaiaAlertForecast/README.md) · Gemini reports 8 of 17 versus 2 of 39 in Gaia DR4. The exported script has a digest mismatch.

## Cosmic expansion history

[Which distance point clears both expansion-speed thresholds?](studies/ExpansionSpeedBounds/README.md) · The joint table passes at z = 0.706. Both six-point controls fail the same thresholds.

## Wide binaries near the escape boundary

[Ten high-speed pairs](studies/BinaryEscape/README.md) · Pairs 53 and 3 need over 50 m/s of extra radial correction in a one-error test with 1.5 times gravity. Doubling the error range removes both flags.

## Repeating fast radio bursts

[FRB 20240209A in 2027](studies/BurstClock/README.md) · Two activity models disagree in late April to early July. The drift fails a longer grouping test. Independent observations pending.

## Doubly deuterated water in 3I/ATLAS

[A prediction from the water and methane spectra](studies/InterstellarWater/README.md) · One ice-layer model gives a lower bound near 3.21% for D₂O/HDO. Different apertures limit the interpretation. Verification pending.

## Two emission lines in Hebe

[Could a thin disk supply half the Hγ flux?](studies/HebeDisk/README.md) Even with the full helium budget, the model gives an estimated ceiling of 19.21% in a stress test. Independent replication is pending.

## Supernova calibration

[Three light-curve fits on the same sample](studies/SupernovaCalibration/README.md) give six reported estimates above the cutoff. Removing a second supernova puts two fits below it. The source digest differs and reproduction is pending.

## The Sun and Moon from Earth

These four studies use modeled horizons and fixed population maps where relevant. They describe possible geometry and residential coverage. Actual observing conditions vary.

| Study | One finding | Records |
| --- | --- | --- |
| [One minute of totality across 75 eclipse paths](studies/Totality/README.md) | For about a minute on 22 July 2009, each second of totality covered more residents’ homes than the entire path of any other event in a set of 75 solar eclipses. | [1](studies/Totality/README.md#r004) |
| [A sunrise over two cities and a rock in the Atlantic](studies/Sunrise/README.md) | In a minute starting around 05:44:34 UTC+8 on 27 September 2027, two 25 km circles accounted for 55.34% or 56.14% of the global sunrise population on two maps. | [3](studies/Sunrise/README.md#r005) |
| [How many homes have the Moon above the horizon?](studies/Moon/README.md) | At 05:54 UTC+8 on 24 December 2026, two maps placed the Moon above the homes of 7.362 and 7.401 billion people. The six-minute interval around this instant exceeded the modeled solar upper bound for the century. | [5](studies/Moon/README.md#r019) |
| [Four horizons during a lunar eclipse](studies/FourHorizons/README.md) | For each of 85 total lunar eclipses, four sites exchange the rising and setting events between the endpoints of the middle 80% of totality. | [6](studies/FourHorizons/README.md#r024) |

[Browse all 103 records by field](https://github.com/ArtificialZeng/ArtificialZeng/blob/main/research/README.md) · Reported findings retain the limits in each study. This edition adds no independent recalculation.

## Earth rotation and timekeeping

[Two Earth rotation projections](studies/EarthRotation/README.md) · From July 2025 through June 2026, one formula exceeded the zero-change baseline’s median absolute error by 55.87 ms. The other curve straddles the 25 ms threshold, leaving the joint claim unresolved.

## Helium spectroscopy of LHS 1140 b

[How precisely can the wind shift be measured?](studies/HeliumVelocity/README.md) At fixed line shape with correlated noise, the interval spans 2.32 km/s. Both zero bulk shift and the published central value pass the separate compatibility test.

## Using one planet to calibrate another

[TRAPPIST-1 b during the transit of h](studies/TrappistChannel/README.md) · Only omitting 1.62 µm changes the flat-spectrum decision under independent errors. Code digest mismatch, replication pending.

[TRAPPIST-1 e and b in two bands](studies/TrappistReference/README.md) · If the reference planet absorbs light in the same band, division weakens the modeled CO₂ signal of planet e. At fixed noise, the reported relative sample size is 2.42× for one hazy reference spectrum and 1.11× for a thin nitrogen model. Both atmospheres are hypothetical.

## Interstellar comet 3I/ATLAS

[How much recoil can water and CO₂ supply?](studies/AtlasRecoil/README.md) At fixed density and gas speed, the idealized supply falls short on all four dates for both fits at a radius of 1.30 km. At 1.10 km, none of the eight comparisons shows a shortfall. Actual thrust remains uncertain. [Model and inputs](studies/AtlasRecoil/verify_3i_atlas_recoil.py) · [Reported output](studies/AtlasRecoil/reported-output.txt)

## Fireballs, asteroid flybys and exoplanets

What changes between an astronomical observation and a public record? The studies below track a measurement through two ways of reading the same bits, a spacecraft position through two archives, and an asteroid observation through to a published circular.

| Rank | Study | Finding | Evidence |
|---:|---|---|---|
| 1 | [Negative energy readings in two fireball light curves](studies/glm/README.en.md) | 708 of 1,853 groups changed sign. Standard decoding yielded sums 11.76 and 28.03 times the corresponding sums of the event API values. | [Offline check](studies/glm/spotcheck.py) · [Totals](studies/glm/results/energy.csv) |
| 2 | [Two satellites at one reported position](studies/glm/README.en.md#positions) | 204 of 2,826 dual-platform records assigned identical coordinates to the two satellites. Both source files were available in 195 cases. | [Catalogue](studies/glm/results/dual_catalog.csv) · [File comparisons](studies/glm/results/attachments.csv) |
| 3 | [Before the circular](#flybys) | In 94 of 1,144 catalogued passes, two stations met the observation criterion before closest approach and the dedicated circular came later. | [Station pairs](data/pairs.csv) · [Circulars](data/papers.csv) · [Methods in Chinese](docs/methods.md) |
| 4 | [Exoplanet masses](studies/PlanetReplay/README.md) | A radius lookup came within 10% of **50 of 50** earlier formula masses and **5 of 50** later literature values for the same planets. The comparison depends on how the reference masses were obtained. | [Planet table](studies/PlanetReplay/replay.csv) · [Offline report](https://github.com/ArtificialZeng/FlybyClocks/raw/refs/heads/main/studies/PlanetReplay/PlanetReplay.html) |

The order reflects the directness of the evidence and its implications for archive users. The two GLM checks share one catalogue. The energy ratios apply only to the two readings of the same instrument data. They cannot revise impact yields.

[![Green traces show standard NOAA group energies, red traces show the public event values. Each step represents 40 ms.](studies/glm/energy.png)](studies/glm/README.en.md)

<a id="flybys"></a>

## Before the circular

By the time the Minor Planet Center published its [circular on 2024 LH1](https://www.minorplanetcenter.net/mpec/K24/K24L71.html) on June 6, the asteroid had already passed Earth about two and a half hours earlier.

Yet [ESA's observers](https://neo.ssa.esa.int/-/2024-lh1-the-second-closest-close-approach) had time to point a telescope in Hawaii at the object before closest approach. Their Meerkat system had issued a close-approach notice. ESA described a close pass and gave no exact timestamp for that notice.

![The discovery mark, second qualifying station, closest approach and circular publication for 2024 LH1, plotted in UTC.](figures/lh1.png)

| 6 June 2024 UTC | What the record shows |
|---|---|
| 09:25:59 | Discovery-marked measurement at station 703. ESA gives 09:21 in its account. |
| 10:34:02 | Stations 703 and T08, about 4,672 km apart, each had two qualifying measurements. |
| 14:00:31 | Closest approach reconstructed from the current orbit. |
| 16:34:03 | Publication time in MPC metadata. |

## The missing clock

[iXam](https://www.ixam.net/en/blog/2026/12/near-earth-asteroids-found-after-passing/) had counted 1,144 cataloged asteroid passes within one lunar distance of Earth's center in 2016–2025. Discovery-marked observations preceded closest approach for 554 passes and followed it for 590. We asked a different question. How often was the first matching object-specific circular published after a pass for which the discovery observation already existed?

The [JPL orbit table](https://ssd-api.jpl.nasa.gov/doc/cad.html) records closest approach in TDB. We converted the Julian dates to UTC before comparing them with observation and publication times. That removes a difference of about a minute.

Our first count was 170. Then we found [a circular linking 2018 GY3 to 2008 GY21](https://www.minorplanetcenter.net/mpec/K18/K18GC3.html). The 2018 announcement came after the April 10 pass. The [2008 circular](https://www.minorplanetcenter.net/mpec/K08/K08G80.html) predated it by a decade. Using the earliest circular across known aliases removed one case. The later identification cannot tell us what observers knew on April 10.

Of the 554 passes, 375 already had a matching circular, **169 had one published later**, and 10 had no match.

## How much had telescopes recorded?

We required two ground stations at least 1,000 km apart, including the discovery station. Each needed two optical measurements at least a minute apart, from the discovery mark up to a conservative cutoff before closest approach. That left 106 cases. Requiring both stations in the [circular index](https://projectpluto.com/mpecs/mpecs.htm) left **94**. The index lists only the first few stations.

![The 94 passes on logarithmic axes. Horizontal distance is the time from both stations meeting the criterion to closest approach. Height is time from closest approach to publication.](figures/pairs.png)

*Each dot represents a pass. Further right means the two stations completed their measurements earlier. Higher means the first circular appeared later.*

The median lead from the two-station criterion to closest approach was 9.33 hours. The separate median interval from closest approach to publication was 11.74 hours. In 63 cases both stations met the criterion at least six hours before the pass.

We also looked in the other direction. Of the 590 passes with later discovery marks, 17 now have earlier measurements on file. An archived exposure does not establish when someone recognized the object. **Neither clock measures missed warnings.** [NASA Scout](https://cneos.jpl.nasa.gov/scout/intro.html) describes how candidates are monitored before formal confirmation.

## Reproduce

Run `python3 verify.py` from the repository root with Python 3.10 or later. The offline check covers 1,303 passes including the 2026 extension, 1,286 objects and 56,925 measurement rows. It checks four timestamps against [circular excerpts](data/circular_observations.csv) in 52 historical and three later cases.

Data snapshot 20 December 2026 UTC. Sources include NASA/JPL Solar System Dynamics, the Minor Planet Center, Project Pluto, ESA and iXam. The station test was exploratory. This independent archive analysis has not been externally preregistered or peer reviewed. It cannot estimate the population of undiscovered objects.

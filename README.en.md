# FlybyClocks · Before the circular

[中文图文全文](README.md) · [Station pairs](data/pairs.csv) · [Circular checks](data/papers.csv) · [Methods in Chinese](docs/methods.md)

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

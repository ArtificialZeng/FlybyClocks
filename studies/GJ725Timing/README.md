# How 366 observing sessions could miss a repeating radio window

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.md)

**An observing schedule can miss the signal because it repeats too regularly.** In one allowed model, none of 366 one-hour observations centered on the star’s upper transit in 2027 fits entirely inside a radio window. The same example still fails when observers can choose any full hour within a three-hour session. The proposed guarantee of two complete observations fails.

## The counterexample

| Parameter | Value in the example |
|---|---|
| Reference radio window center, assumed | 2020-12-11 15:52 UTC |
| Orbital period | 11.219283 days |
| Radio window each orbit | 3.7 hours |
| Closest window center to an upper transit | 2.989933 hours |
| Largest offset admitting the whole central hour | 1.35 hours |
| Largest offset admitting a full hour in the longer session | 2.35 hours |

At this period four orbits almost equal 45 sidereal days. Each time the star reaches its highest point in the sky, the telescope samples a pattern that nearly repeats. The difference between a sidereal day and a civil day matters. A full year includes two upper transits on June 25 at this longitude.

## What is assumed

[Edler et al.](https://arxiv.org/abs/2611.08719v1) report an hour of 45 MHz emission on December 11, 2020. Their 3.7-hour window describes one possible geometry. The example allows any window that could contain a full hour on that UTC date. Its chosen time is hypothetical. The period is within the [radial-velocity estimate](https://arxiv.org/abs/2411.09506v1) of 11.2201 ± 0.0051 days. We assume one identical window per orbit.

Use longitude 6.87° E and latitude 52.9° N, fixed right ascension 18h 42m 46.704386s and declination +59° 37′ 49.409446″. With uniform 86,400-second days, evaluate Greenwich mean sidereal angle as 280.46061837 + 360.98564736629 × (JD − 2451545.0) degrees. Add east longitude and solve for equality with right ascension modulo 360°. Retain transits centered in calendar 2027 UTC.

## How to challenge it

Recover the precise start and end of LOFAR observation 801916, tighten the orbital period with independent velocities and check whether this example survives. A follow-up campaign could vary the hour angle across visits. The test only concerns full-hour coverage. Partial detections are possible, and a failure to detect a signal cannot by itself rule out a planet or establish what caused the original emission.

## Check the result

The [script](verify.py) contains the timing inputs. Its SHA-256 matches the Gemini delivery. The [reported output](reported-output.txt) comes from Gemini’s report. Independent numerical replication is pending. Run from this directory with Python 3.11 or later using the standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```

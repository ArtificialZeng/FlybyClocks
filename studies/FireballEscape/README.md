# How close was the South Atlantic fireball to solar escape?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

**A 10 µrad angular tolerance gives different answers under two coordinate transformations.** For one civilian trajectory, Gemini found a change in velocity that crosses the escape boundary within that tolerance under a simplified Earth rotation. Including an approximation to precession and nutation moves the reported boundary outside the tolerance. The fireball's origin remains open.

[Silber et al.](https://doi.org/10.3847/2515-5172/ae853e) describe two satellite views of the 1 April 2026 event. The two civilian models use those same observations. We take their velocities from [the calibration study, §4.7](https://arxiv.org/abs/2609.06745) and use the Earth state in [the polar meteor analysis](https://arxiv.org/abs/2606.04379). Our [previous study](../FireballPointing/README.md) compared prescribed tracks. Here the velocity can change in any direction.

## What would move the trajectory across the boundary?

At 02:13:14 UTC, fix the peak at 41.9° S, 54.7° W. Put ideal geostationary sensors at 75.2° W and 0°, each 42,164 km from Earth's center. For each sensor, compare the lines of sight at ±0.6 s for a straight track through the peak. Minimize the largest of these four angle changes over inbound velocities of 30–85 km/s that escape Earth's gravity and give nonnegative heliocentric energy on the incoming asymptote.

| Civilian trajectory | Peak altitude | Earth-fixed velocity (km/s) | Rotation only (µrad) | With approximate precession and nutation (µrad) |
| --- | ---: | --- | ---: | ---: |
| 1 | 99.9 km | (3.5, −28.3, 49.7) | 9.5422–9.5441 | 10.5085–10.5105 |
| 2 | 96.0 km | (3.5, −27.7, 49.4) | 14.0753–14.0771 | 15.0415–15.0435 |

For trajectory 1, the simplified rotation gives a negative nominal energy of −30.37 km²/s². The candidate velocity (3.982400, −28.683800, 50.237850) km/s gives **+0.820 km²/s²** at a maximum angle change of **9.799 µrad**. This example answers the original question under the specified approximation.

With the second transformation, shortening the candidate's total duration by 1 ms while keeping the reference track fixed gives a numerical estimate of **9.954 µrad** for trajectory 1. This timing scenario has no independent measurement behind it. A common clock offset would be a different perturbation.

## How much precision is justified?

The table uses the wider intervals in the exported console text. The report narrative raises their lower endpoints by 0.0009–0.0010 µrad. The unverified software uses a truncated nutation series and assumed Earth orientation parameters, despite its label `IAU2006_GCRS`. Treat the calculations as sensitivity estimates. The interval routine and coordinate transformation still need independent review.

A physical classification needs original pixels and timings, satellite ephemerides and attitudes, a moving light centroid model, and a standard celestial frame transformation using measured Earth orientation. No satellite error or probability of interstellar origin is estimated here.

## Verification status

Gemini supplied the [Python code](verify.py) and [reported output](reported-output.txt). The 399 exported lines parse and the central inputs match the task. The original source hash was missing from the text export. [Checksums](SHA256SUMS) identify the files here only. No independent run or external validation has been completed. To check locally, install NumPy 1.22 or later in a compatible Python 3.9+ environment and run `python3 verify.py` in this directory.

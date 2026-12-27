# How far apart are the two satellite views of the April fireball?

[English](README.md) · [简体中文](README.zh-CN.md) · [Project index](../../README.md)

For the 1 April 2026 South Atlantic fireball, two civilian reconstructions give speeds near 57 km/s. The government vector gives about 69 km/s. **A constant camera rotation alone cannot bring the modeled tracks within 112 microradians per endpoint when one track is held fixed.** Sharing the discrepancy between the two tracks changes the answer.

## Why the endpoints matter

Use the [government state in Table 1](https://arxiv.org/abs/2606.04379) and the [civilian stereo study](https://doi.org/10.3847/2515-5172/ae853e), also summarized in [section 4.7 of the calibration study](https://arxiv.org/abs/2609.06745). The two civilian solutions use the same observations.

The benchmark puts each trajectory at latitude −41.9°, longitude −54.7° at peak light. It extends the reported Earth-fixed velocity for 0.6 seconds on either side. Two idealized equatorial satellites sit 42,164 km from Earth’s center at longitudes −75.2° and 0°. These endpoints are synthetic. A fixed camera rotation preserves the angle between its two sight lines. The smallest possible maximum endpoint error is half the difference in arc lengths when measured as angles.

| Civilian track | GOES-East | MTG-I1 | Worst error if shared equally |
|---|---:|---:|---:|
| 1, peak at 99.9 km | 148.59 µrad | 179.10 µrad | 89.55 µrad |
| 2, peak at 96.0 km | 152.36 µrad | 187.58 µrad | 93.79 µrad |

The first two columns hold the government track fixed and let each camera rotate independently. The last column lets both reconstructed tracks meet halfway in each view. Both rows then fit inside 112 µrad per side. The comparison uses that number as an absolute navigation reference. It does not measure pointing drift or give a statistical significance.

## What the calculation leaves open

Duration matters. Gemini reports that shortening the common centered segment to about 0.750 s or 0.716 s, respectively, brings the one-sided fit to the reference threshold. The original time-tagged pixels, satellite positions and motion of the luminous centroid would be needed to test the actual tracks. The calculation does not decide the object's speed or interstellar origin.

## Verification status

Gemini supplied the [program](verify.py). Its digest matches the report. The console output was missing from the export. The [results excerpt](reported-output.txt) transcribes numbers from the narrative. Independent execution and external review are pending. Run `python3 verify.py` here with Python 3.11 or later. [Checksums](SHA256SUMS).

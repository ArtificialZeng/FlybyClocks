# Can a thin disk power half of Hebe’s Hγ emission?

[中文](README.zh-CN.md) · [Python model](verify_hebe_bh_bound.py) · [Reported output](reported-output.txt) · [Astronomy index](../../README.md)

A black hole that powers hydrogen emission can also produce helium emission. Give the black hole **all** the measured He II λ1640 flux of Hebe, an emission source at redshift 10.6. How much Hγ can the same spectrum produce before it exceeds that helium budget?

Gemini reports a numerical upper estimate of **19.21%** in the prescribed stress test, below the 50% threshold. At the central fluxes the estimate is **6.50%**. These figures depend on a specific disk and photon conversion. The actual share of Hγ powered by an accreting black hole remains unknown.

## Two measurements with different corrections

Both rows use integrated energy flux in units of 10⁻²⁰ erg s⁻¹ cm⁻². Keep the total helium flux, including diffuse emission, to give the disk as much room as possible.

| Line | Published value | Treatment |
|---|---:|---|
| [He II λ1640, Maiolino et al., Table 1, upper panel](https://arxiv.org/pdf/2603.20362v5#page=5) | 11.1 ± 1.7 | Divide flux and error by 1.42 for lensing. Use the total alone. |
| [Hγ, Übler et al., Table 1, right column](https://arxiv.org/pdf/2603.20360v2) | 16.0 ± 2.7 | Already corrected for aperture and lensing. The small aperture gives 4.1 ± 0.7 before correction. |

Vary both fluxes independently by up to three quoted errors. High helium and low hydrogen favor the disk. This rectangle carries no joint confidence level. Different emitting regions could experience different magnification or aperture losses.

## One spectrum and one normalization

[Jeon et al.](https://arxiv.org/abs/2604.19075v2) discuss whether each line is individually attainable. Here both lines share an arbitrary nonnegative scale. Any additional source can supply the remaining Hγ. The test uses their simplified conversion in equations 12–13 with a separately specified disk. This calculation does not reproduce their Figure 4.

1. Use a zero-torque multi-temperature blackbody disk with mass 10⁴–10⁵ solar masses, dimensionless accretion rate 0.03–0.30, efficiency 0.057 and radii from 1 to 10⁵ inner radii. The inner radius is six gravitational radii.
2. Count all photons above 13.6 eV for hydrogen and 54.4 eV for helium. In the dust-free, zero-escape approximation, the energy ratio is `R = (0.47 / (0.468 × 0.12)) × (4861 / 1640) × QHe / QH`. The factor 0.468 converts Hβ energy to Hγ energy.
3. The largest allowed fraction for a fixed spectrum is `min(1, F1640 / (R × Fγ))`. For any nonnegative mixture the combined line ratio is a hydrogen-luminosity-weighted average. Such a mixture cannot go below the smallest individual ratio.
4. The script partitions the accretion-rate-to-mass ratio into 1,200 intervals. It bounds the photon counts separately, then compares their ratio with direct integration at eight parameter choices. The cold corner at 10⁵ solar masses and rate 0.03 gives a reported **19.07%** in the stress test. That point and the upper estimate serve different purposes.

## What could change the answer?

Any allowed combination reaching 50% would overturn the result. At the favorable flux corner, the calculation suggests helium emission would need to fall by at least about 62% relative to Hγ to reach half under the same disk assumptions. Competition for ionizing photons, differential escape and gas reprocessing can change the conversion. A cooler disk outside the mass range also changes the comparison.

A useful independent test would pass the same spectra through a photoionization code such as Cloudy and compare the output with matched-aperture JWST spectroscopy. This test leaves both the presence of a black hole and the nature of any stellar population open. See also [stellar scenarios for Hebe](https://arxiv.org/abs/2603.20363v2) and [nebular emission diagnostics](https://arxiv.org/abs/2204.11870).

## Reproduction status

Run `python3 verify_hebe_bh_bound.py` with Python 3.8 or newer and assertions enabled. No downloads or external packages are needed. Compare the output with the [Gemini report extract](reported-output.txt). Its spacing reflects the report export. The script uses floating-point arithmetic with safety margins. Treat “certified” in the raw output as the author's label. A formal rounding proof and independent numerical replication are pending.

The exported script parses and matches the supplied SHA-256 digest, `ed7b7a8ff0a0af29c40cb9c6980b2fe26c0ab057f5e4c8276e67d2ac3c92cbdc` (17,173 bytes, LF). The review checked the source tables, code identity and scope without rerunning the calculation.

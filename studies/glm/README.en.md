# Why did two bright fireballs produce negative energy readings?

[中文报告](README.md) · [All studies](../../README.en.md) · [Energy totals](results/energy.csv) · [Source manifest](data/files.csv)

On 5 August 2023, a fireball lit up the North Pacific. During a bright part of its [public light curve](https://cneos.jpl.nasa.gov/fireballs/lc/2023.217.195449.txt), the [NASA GLM event record](https://neo-bolide.ndc.nasa.gov/service/event/64dbf527c417dd067aaa23ab) included negative energy values from GOES-16. We matched those measurements to the original NOAA files at the same coordinates and times, then checked a second [fireball over New Zealand](https://neo-bolide.ndc.nasa.gov/service/event/62dc8452afd812387ec62aca) observed by GOES-17 in July 2022.

**708 of 1,853 measurements changed sign.** The ratios below compare two readings of the same groups of illuminated pixels. They cannot be used to revise the impact energy of either object.

![Forty-millisecond bins for New Zealand on the left and the North Pacific on the right. The green lines show standard decoding and the red lines show the event API values.](energy.png)

| Event and channel | Negative API values | API sum | Standard NOAA decoding | Ratio | Ratio excluding groups at the upper limit |
|---|---:|---:|---:|---:|---:|
| [North Pacific, 2023, GOES-16](results/samples_2023_G16.csv) | 433 / 888 | 0.105 nJ | 2.942 nJ | 28.03 | 13.10 |
| [New Zealand, 2022, GOES-17](results/samples_2022_G17.csv) | 275 / 965 | 0.167 nJ | 1.969 nJ | 11.76 | 8.67 |
| [Same Pacific event, GOES-18](results/samples_2023_G18.csv) | 0 / 546 | 0.286 nJ | 0.286 nJ | 1.00 | 1.00 |

The graph uses picojoules per 40 ms bin and seconds from the reported UTC second. Totals in the table are in nanojoules. GOES-18 is a check on the decoding of that channel. Viewing geometry, instrument response and time coverage differ between satellites.

## A reproducible numerical signature

The NOAA Level 2 files mark the 16-bit field `group_energy` as `_Unsigned=true`. The same bits can represent −6 when read as signed, or 65,530 when read as unsigned. Applying the declared scale and offset gives approximately −0.000315 or 6.5525 picojoules, respectively.

Reading the stored codes as signed and applying the scale and offset in double precision reproduced all 1,853 API values exactly. An independent [offline check](spotcheck.py) matches each point uniquely by position and time within one millisecond, then uses the standard netCDF4 decoder. This identifies a pattern in published numbers. We do not have the processing history needed to identify which software stage produced it.

Three details limit the interpretation.

- The 2023 and 2022 records contain 239 and 79 groups at the maximum valid code. Every one of the 708 sign changes occurred in a group with at least one masked pixel energy. The true peak brightness cannot be recovered from this check.
- Simply setting negative values to zero still leaves the standard sums 6.30 and 3.78 times larger, respectively. In [a different event in February 2019](results/samples_2019_G17.csv), all 68 negatives in GOES-17 are missing values encoded as −1. They must remain masked.
- The published [US government sensor light curves](https://cneos.jpl.nasa.gov/fireballs/lc/) provide a check on timing and shape. With 40 ms bins and no fitted time shift, cosine similarity changed from −0.085 to 0.646 in 2023 and from 0.114 to 0.766 in 2022. [Five bin widths and four offsets](results/profiles.csv) gave the same direction of change. Those comparisons reuse the same events. They do not calibrate the absolute energy.

<a id="positions"></a>

## Two satellites at one reported position

Among [2,826 dual-platform records](results/dual_catalog.csv), 204 listed GOES-16 and GOES-17 with identical nominal latitude, longitude and height. Using those positions literally would eliminate the baseline needed for stereo triangulation.

![204 records assigned identical locations to two spacecraft. Across 195 complete pairs, the nominal subpoint longitudes in the NOAA headers were about 62 degrees apart.](origins.png)

The first 209 records through 23 April 2020 contain all 204 cases. No further exact coincidences appear among the next 2,617 records in this snapshot. The date boundary is descriptive.

- Both platforms' files were available in 195 cases. Their nominal subpoint longitudes were about 62 degrees apart. All 36,126 listed groups matched source coordinates and times within 2 milliseconds. For the other nine cases only one side was available.
- At least one recorded longitude differed from the corresponding source header by more than one degree in every case. The 46 controls were sampled by year from the other dual-platform records. Available header differences in those controls were below one millionth of a degree. [Per-attachment comparisons](results/attachments.csv)
- The [exploratory reconstruction](results/geometry.csv) yielded 192 height estimates. It uses nominal subpoints and an approximate cloud surface. Across the full catalogue, 28 events had both a usable estimate and a nearby CNEOS height. The median absolute difference was 2.23 km and the largest was 15.26 km. Only five comparisons came from the affected records. There is no evidence here that official trajectories used the repeated coordinates.

## Scope and prior work

The [NASA GLM catalogue](https://neo-bolide.ndc.nasa.gov/) snapshot contains 11,611 records dated 23 July 2017 through 6 October 2026. Detailed checks cover 425 purposefully selected records, including all 36 events with a Very Bright label. Two of the 38 channels with that label showed the sign change. This sample cannot establish a catalogue-wide error rate. The 719 attachments contained 149,112 rows and named 736 distinct source files. We recovered 719 files and left the other 17 marked as missing.

[NOAA documented the unsigned-integer issue in 2017](https://www.ncei.noaa.gov/sites/default/files/2021-08/ReadMe_GLM_Beta.pdf#page=2). [Morris et al.](https://doi.org/10.1111/maps.13926) discuss GLM bolide calibration. This study documents specific records and their numerical consequences. It has not been independently peer reviewed or confirmed by the data maintainers.

## Reproduce

From the repository root, use Python 3.10 or later with assertions enabled. The two central cases can be checked offline once NumPy and netCDF4 are installed.

```sh
cd studies/glm
python -m pip install numpy netCDF4
python spotcheck.py
```

The expected ratios are 11.76424 and 28.02666. The optional `python spotcheck.py --live` fetches the current event records and a second NOAA mirror. A future archive revision may change the live result.

For a full offline rebuild, stay in the same directory. The analysis checks 719 source files by SHA-256, using about 250 MB of temporary space. The last command regenerates the figures and requires a Chinese font.

```sh
python -m pip install -r requirements.txt
python code/analyze.py
python code/check.py
python code/plot.py
```

[Methods in Chinese](METHODS.md) · [Input URLs and hashes](data/inputs.csv) · [Event response hashes](data/events.csv) · [Snapshot checksums](SHA256SUMS)

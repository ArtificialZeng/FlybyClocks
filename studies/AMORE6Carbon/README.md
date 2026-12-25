# Can pair-instability supernovae supply all the carbon in AMORE6-B?

[简体中文](README.zh-CN.md) · [Astronomy index](../../README.md) · [36 models](comparison.csv) · [Reported output](reported-output.txt) · [Companion helium study](../AMORE6Helium/README.md)

**If the tentative carbon abundance holds, none of the 36 models can supply all the carbon and oxygen in the visible gas, even in combination.** The most carbon-rich mixture reaches log₁₀(C/O) = −0.729. The lower end of the published range is −0.55. This test assumes that each explosion contributes the same fraction of its carbon and oxygen to a single gas phase.

[Curti et al.](https://arxiv.org/abs/2611.31355v1) discuss whether explosions of very massive stars can supply enough metals to this galaxy at redshift 5.725. A population can produce enough metal by mass and still produce the wrong proportions of individual elements. We test one possible source of those elements. The paper does not require the entire carbon budget to come from these 36 models.

![All three model grids fall below the provisional lower limit of −0.55. A value of −0.80 lies within reach.](bounds.svg)

## How much would have to change?

The authors in the [paper's summary](https://arxiv.org/pdf/2611.31355v1#page=29) give a provisional range of −0.55 to +0.40. The C IV doublet is sensitive to which exposures are included, as the authors explain in the caption of Figure 2. C/O here counts carbon nuclei per oxygen nucleus. The conversion from an ionic ratio to an elemental ratio depends on the ionization model.

|Assumed log₁₀(C/O)|Minimum fraction of visible carbon from outside the 36 models|Alternatively, required enhancement of carbon retention relative to oxygen|
|---|---:|---:|
|−0.80 · metal-poor plateau|0%|None|
|−0.55 · lower endpoint|33.75%|1.51×|
|−0.30 · direct estimate, §6.5|62.74%|2.68×|
|+0.20 · preferred fit, §8|88.22%|8.49×|

These are separate scenarios. The first gives the added source every advantage by allowing it to supply carbon without oxygen. The second keeps the source list fixed and relaxes equal retention. Neither measures what actually happened in the galaxy. At −0.55 the reported carbon floor falls to 33.63% if every isotope is shifted by half a unit in the last printed digit in the direction most favorable to the models. This stress test addresses rounding alone.

## Why mixing cannot close the gap

For each model, divide the mass of each isotope by its mass number and sum within each element. If the retained ejecta from explosion *i* contribute Oᵢ oxygen nuclei, the mixture's linear C/O is the mean of the individual ratios weighted by Oᵢ / ΣOᵢ. All 36 models eject oxygen. With nonnegative contributions and some oxygen present, the largest single ratio bounds every mixture. Dilution by gas free of both elements leaves the ratio unchanged.

|Grid|Models|Largest log₁₀(C/O)|Model attaining it|
|---|---:|---:|---|
|[Heger & Woosley, Table 3](https://arxiv.org/abs/astro-ph/0107037v2)|14|−0.728807|HW 65, a 65 solar mass helium core|
|[Umeda & Nomoto, Tables 15–18](https://arxiv.org/abs/astro-ph/0103241v4)|4|−0.798755|UN 150, initial mass 150 solar masses|
|[Takahashi et al.](https://arxiv.org/abs/1803.06630) · [VizieR](https://doi.org/10.26093/cds/vizier.18570111)|18|−0.919001|TKNM 260, initial mass 260 solar masses|

HW 65 is a stripped core. Restricting the comparison to the 22 whole-star models moves the maximum to UN 150. Using only initial masses from 140 through 260 solar masses, with the approximate conversion in Heger & Woosley equation (1), leaves the combined maximum unchanged.

## What could overturn this result?

New spectra could move the inferred log₁₀(C/O) to −0.80, where a mixture is possible. At fixed temperature, density, oxygen flux, escape and calibration, reducing the product of the nebular C IV flux and its ionization correction to 66.25% of the value implicit at −0.55 would reach the nominal maximum. This conditional conversion gives no detection significance. A new yield grid, multiple gas phases or selective loss of oxygen could also change the inference. The test leaves open which stars ionize the galaxy today.

## Evidence and reproduction

Gemini supplied the analysis, [Python program](verify_amore6b_pisn.py) and [output transcript](reported-output.txt). We rebuilt [the input](pisn.dat) from the three sources and matched its digest and the program digest to the delivery. We did not independently rerun the analysis. The chart and [CSV](comparison.csv) use the reported per-model rows.

**Open discrepancy.** In section 7 of the transcript, the check for the maximum silicon-to-oxygen ratio repeats the minimum, 0.0250719782, while the interval line gives 0.2482755239 as the maximum. We retain both entries for audit and withhold the silicon interval pending reconciliation. The carbon comparison uses the separate results in sections 2–5.

Run these commands from this directory with Python 3 and a SHA-256 utility.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify_amore6b_pisn.py
```

To reconstruct the input, copy [pack_pisn.py](pack_pisn.py) into an empty directory. Save the [HW PDF](https://arxiv.org/pdf/astro-ph/0107037v2) as `hw.pdf`, the [UN PDF](https://arxiv.org/pdf/astro-ph/0103241v4) as `un.pdf` and the [VizieR TSV](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/857/111&-out.max=unlimited) as `tk.tsv`. The script takes the PISN rows in Table 2 and their yields in Table 3. Isotope masses are in solar masses. The TSV includes a request timestamp, so its digest changes on download. Compare the 2,911-byte result with the last entry in [the source manifest](source.sha256).

```sh
pdftotext -layout hw.pdf hw.txt
pdftotext -layout un.pdf un.txt
python3 pack_pisn.py
```

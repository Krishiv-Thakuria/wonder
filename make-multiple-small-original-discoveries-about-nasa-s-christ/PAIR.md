# Separating the two stars at Mon-6975

**When Gaia measured both stars at once, the southwestern one changed far more.** On 27 April 2016 it was at 49% of its usual light, while the other was within 2% of its own median. Roughly a decade later TESS saw five dips in the combined light over twelve days.

![Side by side time series with the separate Gaia measurements above and TESS below](results/mon6975.png)

## What was already known

[Stauffer et al. (2015), sections 4.3–4.4 and Table 1](https://arxiv.org/abs/1501.06609) reported the optical pair, found a 2.8-day timescale in the 2011 CoRoT observations and inferred from spectroscopy that the southwest star was probably responsible. The new contribution is a **resolved photometric test** using the [December 2026 Gaia release](https://arxiv.org/abs/2612.06191), plus a separate record of the latest dips. Variability, the optical pair, the proposed component and the timescale all predate this work.

The historical 2MASS J06395318+1001137 coordinate lies nearer the **northeast** source. A nearest-position match alone can pick the wrong star. [Catalog comparison](results/pair_sources.csv) at Gaia's 2017.5 reference epoch gives a separation of 2.277″.

| Component | Gaia DR4 source | TIC 8.2 | Parallax, mas | Proper motion in RA* and Dec, mas/yr |
|---|---|---|---:|---:|
| Southwest | 3326922624292284800 | 714718743 | 1.381 ± 0.060 | −1.95, −3.44 |
| Northeast | 3326922628587360128 | 220290423 | 0.560 ± 0.071 | +2.16, +7.84 |

The southwest star is Mon-7852 in [Flaccomio et al. (2023), sample c, entry 3522](https://doi.org/10.1051/0004-6361/202244872). The fainter star's parallax and proper motion differ substantially. Both have automated young-star classifications in Gaia, with scores of 1.00 and 0.58 respectively. These labels alone do not establish physical association.

## Resolved photometry

* Start with Gaia's calibrated G band. Match transits with time differences below 8.64 seconds. Keep both detections only when each has at least seven field CCDs, flux/error above 20, full across-scan window flag and zero photometric flags across AF1–9. See [ESA's epoch data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html). We avoid BP and RP because spectral windows overlap. The largest retained time difference is 0.043 seconds or less. Convert barycentric TCB times to TDB with Astropy.
* [32 accepted pairs](results/paired_transits.csv) form 22 visits after grouping observations separated by at most a day. Compute the median absolute deviation of visit medians, 0.1323 mag southwest and 0.0122 mag northeast. The ratio is **10.81**. A paired bootstrap over visits gives a descriptive 95% interval of 4.13–25.58. The smallest ratio after deleting one visit at a time is 9.00. Requiring all nine CCDs still gives 8.49. [Sensitivity table](results/resolved.csv).
* All 11 changes between disjoint chronological visit pairs (1→2, 3→4, …) were larger in the southwest. Under independent, equally likely signs a two-sided exact binomial test gives 0.00098. This is a conditional check. It assumes exchangeable changes, and scanning geometry or correlated visits can break that assumption. Neither the bootstrap nor this test establishes physical causation.
* On 27 April 2016, BJD TDB 2457505.780 approximately, the southwest star had G=17.929 versus its clean-transit median 17.147, while the northeast star had G=17.355 versus 17.366. Both have eight valid G samples in that transit. The large scatter difference remains without this date. The observations support the earlier assignment, although they do not identify the source of any particular later dip.

## Unresolved observations

In December 2026 TESS sector 111 records five depressions near BTJD 4378.63, 4381.48, 4384.10, 4386.85 and 4389.60. A [separate audit of the earlier flagged week](EARLY.md) finds two possible additional dips. The five clean times were selected by eye, with approximate central-pixel contrasts of 18%, 12%, 16%, 22% and 22%. The third follows a data gap. All five show their largest local loss in the pixel nearest the pair. [Images and window diagnostics in numerical form](results/other_dips.csv). No extrapolation of phase between instruments is attempted.

With the historical period fixed to 2.8 days, split the first four complete cycles in this sector into 28 bins each. For every phase take the smallest deficit across all cycles relative to individual cycle medians, then maximize that minimum over phase. The common deficit is 8.10%. Only 186 of 21,952 exact relative circular shifts of the four profiles match or exceed it. Changing aperture and using 20–40 bins gives fractions 0.0064–0.0101. [Rotation tests](results/rotations.csv). This is an exploratory alignment check after inspecting the sample. It assumes independent cycle offsets under the null and is not a survey-wide false-alarm rate.

The strongest central-pixel periodogram peaks were 2.815, 2.767 and 2.787 days in sectors 33, 87 and 111. Sector 6 instead peaks around 11 days. In a separate [fixed-period analysis](results/cycles.csv), remove a linear trend and fit a sine and cosine at the published period to hourly medians. Compare the explained variance against 20,000 permutations of 24 or 48 consecutive retained samples. This preserves short-timescale structure within blocks. It can underestimate chance alignments in light curves with longer correlations. Sector 111 has tail fractions 0.00020 and 0.00405. The amplitude peaks in the target pixel in all four sectors.

## Another long-lived rhythm

![Four TESS seasons at Mon-1165](results/mon1165.png)

Mon-1165 (NSV 17022, 2MASS J06404192+0943551, Flaccomio 4651) had a 5.5-day signal in the earlier literature. In four separate TESS windows across 2018–2026, the strongest peak in the central pixel is always between 5.49 and 5.61 days. The fixed-period term explains 46–75% of the variance after a linear trend. In the 48-sample permutation test, none of 20,000 shuffles match the observed power in each of the first three windows. For 111 the fraction is 0.00645. The peak amplitude is on the nearest pixel except in sector 87, where it is one pixel away and only 2.4% higher. A similarly bright neighbor 21.9″ away limits attribution. This is evidence for a recurring signal at the position, without a secure rotation measurement or continuous phase tracking.

## Negative and ambiguous cases

[All seven additional targets and four sectors each](results/other_sectors.csv) are included. The historical Mon-378 and Mon-566 positions have apparent December fades. In difference images their centroids shift by about 0.8 pixel and their largest losses are on other pixels. Brighter nearby variables Mon-525 and Mon-456 are plausible contributors. We withhold those assignments. Mon-1076, Mon-1131 and Mon-1580 have inconsistent periodogram peaks across windows. No claim of disappearance follows from these short and crowded data.

Prior searches through 28 December 2026 UTC included the Mon, TIC, 2MASS, Gaia and NSV identifiers, CoRoT 616803898, paired-star descriptions, Gaia, TESS, 2.8 days, 5.5 days and the cluster name. I found no publication giving this resolved Gaia comparison, this December dip sequence or this four-window recurrence test. The searchable literature can lag the data release. The priority of these measurements is unverified.

## Run

After installing the requirements in [README](README.md), run the following. The Gaia calculation stands alone. The TESS steps fetch 28 cutouts. Run the scripts in order to regenerate the figures.

```sh
python resolved.py
python train.py
python cycles.py
python pairfigure.py
```

Data from ESA's Gaia mission, processed by the Gaia Data Processing and Analysis Consortium, [Gaia Collaboration 2016](https://doi.org/10.1051/0004-6361/201629272) and [Gaia Collaboration 2026](https://arxiv.org/abs/2612.06191), via [ESA TAP and DataLink](https://gea.esac.esa.int/archive/). NASA TESS and MAST acknowledgements are in the README.

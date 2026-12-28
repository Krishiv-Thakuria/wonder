# How much of the familiar rhythm came through?

At Mon-56, a wave that usually takes about six days to repeat was hard to see across 134 visits in 2020–21. Two years later it accounted for more than half the measured fluctuations. At Mon-21, a strong three-day signal in 2019–20 became much weaker by 2023–24. Both stars still varied in their quieter seasons.

![Two amplitude histories above four light curves folded on previously reported periods](results/rhythms.png)

The lines fit the ASAS-SN circles. The open diamonds come from another telescope. Each column places the fitted peak in the middle of the cycle. The horizontal alignment of different seasons is arbitrary.

## What the numbers mean

We fit a sine wave of fixed duration to each July–June season, letting its height and timing change. **Semi-amplitude** is the fitted rise from the middle to the top of that wave, in millijanskys. The fraction explained compares the improvement over a constant level per camera and reference. It need not measure a change in rotation. Several dips of varying strength, a changing spot pattern, a shift of phase within a season or light from a companion could affect this statistic.

| Star and duration | Season starting in July | Visits | Semi-amplitude | Approximate simultaneous range | Fraction explained |
| --- | --- | ---: | ---: | ---: | ---: |
| Mon-21, 3.15 d | 2019 | 34 | 0.204 | 0.137–0.270 | 79.0% |
| | 2023 | 46 | 0.065 | 0.019–0.110 | 29.0% |
| | 2025 | 31 | 0.154 | 0.069–0.240 | 63.6% |
| Mon-56, 5.7957 d | 2020 | 134 | 0.015 | 0–0.038 | 2.8% |
| | 2022 | 78 | 0.134 | 0.095–0.174 | 57.6% |

The stronger and weaker seasons were selected **after inspecting the results**. The 2019 vs 2023 and 2020 vs 2022 ranges stay separate for all four block lengths tested. The Mon-21 recovery in 2025 is less secure because the 2023 and 2025 ranges overlap. Mon-21 has just one usable ASAS-SN camera under these cuts. All five contribute for Mon-56. Its 2020 estimates span 0.009–0.022 and its 2022 estimates 0.128–0.149 mJy when each camera is left out in turn. No claim that the weaker waves vanished.

### What other instruments saw

* In [TESS sector 33](results/tess_transfer.csv), during the 2020 season, these two stars were observed at almost identical times. The fitted 3.15-day wave accounts for 85% of the central-pixel variance at Mon-21. At Mon-56 the 5.7957-day wave accounts for just 1.9%. Spearman correlations of the two ground fits with the corresponding TESS brightnesses are 0.91 and 0.12. In December 2026 the short Mon-56 window again shows a large projection at 5.7957 days. It contains only two main troughs. See the [individual events and their limitations](README.md#two-returning-blinkers).
* We evaluated the ASAS-SN models at the [ZTF times](results/matched_dates.csv) without retuning phase. At Mon-56 the rank correlation with corrected g brightness was 0.90 over nine nights in 2022 and 0.10 over nine in 2020. None of [250 comparison stars](results/matched_fields.csv) on those 2022 nights had a correlation as high, versus 78 of 250 in 2020. This is a small consistency check. Eight of nine 2022 frames carry image-level bit 22 even though source flags are zero. Only one frame remains if we demand zero image flags. A current ZTF science header defines bit 22 as extensive masking of tracks. A shared image issue deserves caution.
* Mon-21 is inside a **bright-star halo warning** on every ZTF DR24 detection examined (field 513, channel 22). With only that flag allowed, correlations with the model were 0.95 across 38 g nights in 2019 and 0.45 across 33 in 2023 after field correction. The [uncorrected g and r comparisons](results/ztf_transfer.csv) also favor stronger variation in 2019. The [separate image test](PHASE_RESULT.md) supports the drop and recovery in 36 individual frames. Both TESS and these ground instruments blend the 1.18″ neighbor of Mon-21.
* The [five control stars](results/rhythm_refs.csv) from the GQ Mon follow-up share the ASAS-SN field. At Mon-56’s period none exceeded 0.018 mJy in 2022. At Mon-21’s period none exceeded 0.017 mJy in 2019. These comparisons are not selected for proximity to the blinkers. Some control signals are appreciable in other seasons, reaching 0.082 mJy at 3.15 days in 2025.

## Could gaps alone explain it?

In [20,000 trials per scenario](results/recovery.csv), put the larger fitted sine on the weaker season's dates at a random phase. Add that weaker season’s fitted residuals with a random sign shared within each week. Refit using the original periods. The middle 95% of recovered semi-amplitudes are 0.178–0.230 mJy for Mon-21 and 0.121–0.148 for Mon-56. The real weak measurements are much smaller. Shifting the injected period by 1% can damp the recovered wave, especially for Mon-21. Even searching ±3% in period, the strongest weak-season fits give 0.066 and 0.015 mJy. This simulation tests the specific hypothesis of a coherent signal viewed through the sampling gaps. It cannot resolve changes in phase stability or waveform.

## Reproduction and uncertainty

In the [README environment](README.md#reproduce), run

```sh
python rhythms.py
python cadence.py
python rhythmplot.py
```

* ASAS-SN Sky Patrol V3 g [visits for Mon-21](results/visits21.csv) and [Mon-56](results/visits56.csv) use the [same grouping and quality cuts](FOLLOWUP.md#reproduction). Times are BJD − 2457000. Keep 2018–2025 seasons with ≥30 visits and ≥100 days of span. Fit by equal-visit least squares with sine, cosine and a separate intercept for each camera/reference. Time of maximum in cycles is `phase` relative to that time origin. [All fits](results/rhythms.csv) include alternative historical durations, the strongest of 241 trial periods within ±3%, adding the first harmonic, a looser 0.20 mJy error cut and nightly bins per camera. The two main differences persist.
* For approximate joint 95% ranges, delete each seven-day block in turn. Center the resulting two-component coefficient estimates and scale by the jackknife factor √((B−1)/B) for B blocks. In each of 30,000 draws, sum these vectors with independent random signs per calendar block shared across targets. Divide each sum’s length by the root sum of squared vector lengths for its season. Use the 95th percentile of the maximum over 14 seasons as a common multiplier of those scales. Project the resulting disks onto nonnegative amplitude. Repeat for 3, 14 and 28 days. These estimates assume limited correlation between blocks, and can be imprecise with few blocks. They cover this family of fixed-period fits only.
* ZTF uses DR24 nightly medians with positive errors under 0.1 mag, 13.4–20 mag and zero source flags at Mon-56, or only bit 12 at Mon-21. See [ZTF documentation](https://irsa.ipac.caltech.edu/data/ZTF/docs/), Science Data System Explanatory Supplement §§10.3 and 10.6. ZTF times use heliocentric JD minus 2457000. For each selected season take up to 250 nearest clean objects on the same channel, 0.5–25′ away and within 0.75 mag of the target median, measured within 0.15 day of every target night. Remove the ensemble median magnitude offset on each night. No variability cut. The table reports comparisons of ranks, without interpreting them as false-alarm probabilities. For the chart we subtract one fitted constant per instrument/reference from nominal g fluxes. TESS uses half-hour medians of the nearest sky-subtracted pixel, with the [same cuts as the first search](README.md#reproduce).
* [Stauffer et al. 2015](https://doi.org/10.1088/0004-6256/149/4/130) describe a 3.15-day waveform in 2008 at Mon-21 and changes by 2011, and a 5.83-day model for Mon-56. [VSX](results/identities.csv) supplies 3.1630678 and 5.7957 days. The reported durations, generic variability and changing morphology are known. Searches with Mon numbers, aliases, telescope names and dates did not identify these particular season comparisons. The proposal concerns dates and strengths only. See [survey credits](README.md#prior-art-and-credits) and [ZTF data credits](OPTICAL.md#data-credits). Live ASAS-SN reductions may change.

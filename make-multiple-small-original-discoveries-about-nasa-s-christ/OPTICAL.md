# Which stars changed most between observing seasons?

We picked two seasons on each side of a summer break, then asked whether both later seasons were brighter or fainter than both earlier ones. **Five of 529 stars stood out in red light. All five changed in the same direction in the green filter as they did in red.** Three brightened and two faded. These are comparisons of measured states of candidate members, with seasons named for the July in which they start.

![Nightly detections and seven years of seasonal medians in two filters](results/seasons.png)

| Star | Earlier → later seasons | Change in red, green (mag) | What to look for |
| --- | --- | ---: | --- |
| Mon-94, NSV 3111 | 2020–21 → 2022–23 | −1.03, −0.82 | A bright season in 2022 followed by two more. A nearby bright star makes the size of the change uncertain. |
| Mon-423, V366 Mon | 2020–21 → 2022–23 | −1.29, −1.10 | The red median returns to a low state in 2024. Similar faint seasons in 2018 and 2021 give a recurrence to test. |
| Mon-935, NSV 17069 | 2018–19 → 2020–21 | +0.86, +0.62 | Most of the drop is already visible in the 2020 season. Some light returns by 2024. |
| Mon-349 | 2021–22 → 2023–24 | +0.85, +0.84 | It faded over multiple years. The 2023 and 2024 red medians differ by only 0.02 mag. |
| Mon-491, GQ Mon | 2020–21 → 2022–23 | −0.99, −1.30 | It moved from a very scattered faint season to a comparatively steady bright one in 2023. It had also been bright in 2019. |

A negative change means brighter. The numbers compare **means of two seasonal medians in magnitudes**, equivalent to ratios of geometric means in flux. No extrapolation through daylight or the summer gaps. For example, the two later seasons of Mon-349 have about 46% as much red light as the earlier pair. The split summarizes the data and need not be the onset of a change.

## Reproduce

From this folder in the [README environment](README.md#reproduce), run

```sh
python seasons.py
python compare.py
python optplot.py
python shuffle.py
```

The first command downloads a public partition of about 1.2 GiB, matches it and computes field statistics. The last does 79,350,000 star permutations, in batches. Use `python shuffle.py --trials 100` for a smoke test only. Untracked caches default to `data/` or set `NGC_DATA`. Tables are generated in `results/`. Use a fresh cache after changing cuts.

## Selection and sensitivity

* **Footprint.** [Flaccomio et al. 2023](https://doi.org/10.1051/0004-6361/202244872), sample c (2,257 candidates), matched to one ZTF DR24 HATS tile, nested order 5, pixel 5909. Each ZTF object goes to its nearest catalog position. Within 0.8″ and field 513 we keep the object ID with most epochs for each band. No stitching across cameras. This is an incomplete sample of the cluster.
* **Measurements.** Require at least 60 recorded epochs per object, zero catflags, 13.4 ≤ magnitude < 20.5, 0 < uncertainty < 0.10 mag. Collapse to medians within integer heliocentric MJD. Keep July–June seasons with ≥12 nights spanning ≥60 days. Require four consecutive eligible seasons in both g (band 1) and r (band 2). See [season medians and object IDs](results/seasons.csv).
* **Ranking.** For each eligible split 2020–23 orient the r magnitudes toward the mean change. Subtract the larger of the two oriented earlier medians from the smaller of the two later ones. Maximize over split years and [rank all 529](results/ranking.csv) by this gap. The fifth gap is 0.464 mag and the sixth is 0.311. The table above reports the mean contrast, not this minimum separation. Both bands were inspected during exploration. The g comparison is a consistency check.
* **Detector controls.** All five lie on readout channel 5. For each star and filter, take up to 250 nearest field objects within 15′ on that channel, within 0.75 mag of its typical brightness, covering all four seasons and >5″ from every sample-c position. No cut on variability. Among [37–250 comparisons per test](results/controls.csv), none changed as much in absolute value. Median shifts of controls are all smaller than 0.012 mag. A common offset is implausible. Blends, brightness-dependent selection and variable nebulosity remain possible.
* **Sampling.** Restricting to [nights with both colors, or just November–February](results/conditioned.csv), preserves the direction of all ten contrasts. Some winter samples are sparse, down to two g nights at Mon-935. A [second pointing, field 1507](results/alternate_field.csv), has incomplete coverage but gives the same signs comparing 2018 to 2023 in red for all five. In particular, Mon-349 goes from 16.01 to 16.72 mag and Mon-935 from 17.35 to 17.98. Those are different comparisons from the four-season contrasts. Faint intervals can be censored by the detection and error cuts, especially in g.
* **Chance persistence.** As a separate stress test, replace nights by paired g and r block medians within seasons. Require at least three paired blocks per season (two for 60 days). Take seasonal medians of blocks and maximize the lesser of the two bands’ gaps over both directions and eligible years. Shuffle paired blocks among eligible seasons of the same star, preserving counts. Repeat 50,000 times, searching all 529 stars on each draw. Report the fraction of whole-search maxima at least as large as the observed maximum, with one added to numerator and denominator. At [30 days](results/shuffle30.csv) it is 0.069 (Mon-94), at [60 days](results/shuffle60.csv) 0.181 (Mon-94), and at [15 days](results/shuffle15.csv) 0.013 (Mon-491). These are sensitive to the assumed duration of correlations. Real young stars can retain memory for longer than these blocks. No claim of a unique transition, fixed period or formally significant new class follows.

## Identity and prior work

The [position audit](results/optical_ids.csv) links the 2MASS and Gaia DR3 names to Gaia DR4 positions within 0.08″ and to AAVSO VSX within 5″. Mon-349 changed Gaia identifier between releases. I found no VSX entry that close to Mon-349. The other four are known variables without a period in this VSX snapshot. Mon-94 lacks a DR4 parallax. Mon-935 has 1.01 ± 0.08 mas and deserves a membership check. The measurements concern stars in this field without presuming that each is at the cluster distance.

[Cody et al. 2014](https://arxiv.org/abs/1401.6582) already report aperiodic variation of Mon-423 and Mon-491 in the CoRoT and Spitzer campaign. [Stauffer et al. 2016](https://arxiv.org/abs/1601.03326) study the stochastic variability of Mon-491. Searches using Mon, 2MASS and variable-star names did not locate these particular four-season comparisons. This does not establish priority. SIMBAD bibliography queries were unavailable during the search, and cataloged variability, older behavior and future recoveries are separate questions.

## Data credits

[ZTF DR24 light curves, DOI 10.26131/IRSA598](https://www.ipac.caltech.edu/doi/10.26131/IRSA598) accessed via [AWS Open Data](https://registry.opendata.aws/ztf/) on 28 December 2026 UTC. [ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html) is supported by the NSF and the ZTF partnership. Caltech Optical Observatories, IPAC and the University of Washington conduct operations. NASA funds the [NASA/IPAC Infrared Science Archive](https://irsa.ipac.caltech.edu/ack.html), which Caltech operates. Also used ESA Gaia / DPAC, CDS VizieR, the AAVSO International Variable Star Index and 2MASS identifiers. See the [Gaia analysis](PAIR.md) for release links.

# Can the orbits on either side of a gap predict a missing planet?

**There are 80 period predictions to check on 51 stars.** No light curve was used to choose among them. This is an experiment in where to look. The numbers below show why precise agreement on a period is weak evidence by itself.

![Test with middle planets hidden](chainpairs.png)

## Catalog trial

The measured period of Kepler-80 g agrees closely with a prediction from two of its neighbors, as described by [Shallue & Vanderburg](https://arxiv.org/pdf/1712.05044#page=16). To see how broadly this works I used the [Lissauer et al. catalog, table 1](https://iopscience.iop.org/article/10.3847/PSJ/ad0e6e). It includes Kepler-80 g, missing from the earlier cumulative KOI file used in the timing study. I use the first status letter P and require a positive period to define neighbors. This includes candidates and excludes single transits with estimated periods.

For three consecutive planets with frequencies a, b, c in order of increasing period, try the relation

    (j − 1) a − (j + k − 1) b + k c = 0.

For each choice of j and k independently from 2 through 5, solve for the missing frequency. Keep predictions if both adjacent period ratios are within 4% of j/(j−1) and k/(k−1), respectively. This describes a possible three-body resonance. The frequencies alone cannot establish resonance. [Siegel & Fabrycky](https://arxiv.org/abs/2104.14665) discuss how the relevant angles behave over short and long baselines.

I hid each member of every consecutive triple separately. The test lets the best of several guesses count. It is optimistic, since it uses the true position of the gap and credits a match anywhere on the list.

| Hidden position | Total trials | At least one prediction | All guesses | Within 0.1% | Within 1% |
|---|---:|---:|---:|---:|---:|
| Inner | 369 | 111 | 440 | 6 | 19 |
| Middle | 369 | 172 | 348 | 6 | 28 |
| Outer | 369 | 107 | 332 | 6 | 13 |

All six precise middle matches belong to Kepler-60, Kepler-80 and Kepler-223. These triples overlap, so the counts in this table cannot be treated as independent. The [best guesses](chainhidden.csv) include all trials with a prediction. The [full list of possible orbits](chainslots.csv) uses the intact catalog including possible extensions at both ends.

## Two predictions of the same missing period

In systems with four or more measured periods, hide an interior planet. First predict its period from the two flanking orbits. Then predict it as an extension of the two orbits to its left or of the two orbits to its right. Require the same integer ratio on the shared edge. For each middle prediction take the extension that agrees with it most closely. The estimates share one known planet and their errors can be related.

Of 197 interior positions, 20 have an estimate with agreement to 1%. The [28 estimates on these 20 positions](chaintestpairs.csv) include five within 0.1% of the measured period and six within 1%. Taking just the most closely agreeing pair would retain only two of those five precise matches. For Kepler-80 b it would give 6.244 days instead of about 7.054. For Kepler-221 d, agreement to about eight parts per million coexists with a period error of 17.5%. The table also includes the poorer agreement cases. I used these examples to design the following search.

## Prospective light-curve test

Reinsert all known objects and apply both equations to the actual gaps. Of [351 possibilities](chainpairs.csv) on 100 fields, retain agreement to 1%, a center period of 1.2 to 65 days and no overlap with the [76 Kepler timing fields](beatstars.csv). This gives [80 trials](chainpred.csv) on [51 stars](chainstars.csv). The tightest agreement belongs to a predicted 6.74714-day orbit on Kepler-1530. No listed period for these stars lies within 1.1% of a predicted center. We still need to check other catalogs, earlier searches and timing aliases.

The SHA-256 of chainpred.csv is aa547faa71c993b1c978eaaa3a4eec100054cbdae37ec951d7f9793b2f091bd5.

1. Use Kepler long cadence, keeping quarters 1, 4, 7, 10, 13 and 16 for later. Remove [catalog windows](chainmasks.csv) for all dispositions, including the two single events at their listed times only. Catalog fits use the full mission. This split reserves photometry conditional on those fits. Other researchers may already have searched these stars.
2. Search for a periodic dip and a brightening separately within 0.1% of each middle prediction. Also run a wider search within 1%. Use the weaker of raw and corrected local scores on the grid in [the timing search](BEATS.md), with no timing modulation. Keep one dip and one brightening per interval across all transit durations, with at least five valid events spanning three quarters. Publish all fitted periods, times and widths before opening the six held quarters.
3. Test the fixed forecasts. Require at least three windows positive in both flux products spanning at least two quarters, a weaker score of at least 3.5 and a score of at least 2 after dropping the strongest event in each product. Compare against 8,192 independent quarter shifts, sharing the orbital phase fraction across stars and forecasts in a quarter. Use the survey maximum over both signs and all narrow trials as the primary comparison. A second comparison includes both widths of the period search. At most 408 maxima can equal or exceed the score for a pass in that family. Report both comparisons.
4. Inspect serious signals for stellar variability, previously known or misidentified events, contamination, other periodic dips, source location and instrument effects. A statistical pass selects a signal for inspection only.

## Reproduce

Run the offline checks and redraw the plot with the standard dependencies.

    python chainverify.py

To rebuild the tables from the [journal data file](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt), run

    python chainlist.py --fetch
    python chainpair.py
    python chainverify.py

The source checksum is checked before parsing. Times are in days relative to BJD 2454833, adding 67 days to the table's time coordinate. Durations are in hours. Negative periods in the source mark single transits.

## When a brightening becomes an apparent dip

A test before using mission photometry exposed a way to pass all the timing checks with no transit. The local filter estimates normal brightness from intervals immediately before and after a putative event. If a star brightens in one of these intervals once per orbit, it can make the center look dim every time.

I used the first target's two proposed orbits and known exclusion windows, with artificial cadence times and brightness. Simulate 18 quarters with gaps, partially shared noise in the two products, a smooth variation in the raw product, and masked 2,900 ppm signals. Inject either a 350 ppm dip every 6.748622 days or, in a separate run, a 350 ppm brightening every 6.717450 days. Use the same search grid, epoch fits, held quarters and shift procedure as for observations. Only this simulated field enters the maxima. These checks do not estimate the false alarm rate on real stars.

| Injection | Best matching sign and range | Held windows | Score | Left loss | Center loss | Right loss |
|---|---|---:|---:|---:|---:|---:|
| Dip | Dip, narrow | 40 | 7.67 | 1 | 352 | 65 |
| Dip | Dip, wide | 38 | 6.88 | 16 | 329 | 40 |
| Brightening | Brightening, wide | 45 | 7.96 | −2 | −376 | −6 |
| Brightening | **Dip, wide** | 44 | 5.18 | **−363** | **17** | 11 |

The last three columns are signed losses of light in ppm from the corrected channel. Negative means brighter. I added this diagnostic after seeing the false positive. At each forecast, fit a line through intervals 1.9 to 3.4 durations away. Subtract each nearby interval and the center from that line separately. Require at least three exposures and half a duration of good samples per interval. The false dip about four hours after the brightening has 35 complete windows, giving a mean center loss of 17 ± 46 ppm in corrected flux and 20 ± 50 ppm in raw flux. The preceding comparison interval is 363 ± 36 ppm brighter in corrected flux. Errors are standard errors across events. [Both products and all passing fits](chainmock.csv) are included.

The synthetic tests use +1 for a dip, −1 for a brightening. The new diagnostic will run on both signs. It leaves the published statistical comparison unchanged.

    python chainflux.py
    c++ -std=c++17 -O3 beatgrid.cpp -o beatgrid
    python chainmock.py

## Photometry stages

The first stage retrieves only the training dates. Set mask half-widths to 1.2 catalog durations or 0.08175 days, whichever is greater. Keep both single-event masks without repetition. Search centered on the middle prediction, preserving the alternative extension as a comparison in chainpred.csv. Each prediction is indexed by its one-based row number. Where no trial has five valid events in three quarters the interval is recorded as unfilled in the audit count.

    python chainfetch.py train
    python chainscan.py
    python chaincheck.py

The later stage requires the recorded chainclocks.csv and its SHA-256 in chainsha.txt. For each held forecast, count quarters containing events dim or bright in both products as appropriate. All 8,192 shifts use the same fractional offset for every trial in the same quarter.

    python chainfetch.py test
    python chainhold.py
    python chaincheck.py --test
    python chainwings.py

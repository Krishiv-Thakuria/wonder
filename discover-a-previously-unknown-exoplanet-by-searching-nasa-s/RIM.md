# A second crossing outside a very short orbit

If the first planet crosses close to the middle of its star, a more distant planet sharing its orbital plane can still transit. I selected [128 new Kepler fields](rimhosts.csv) using the short orbit's published period and duration. No new planet is presumed. Catalog entries include candidates, and even one clear dip can be due to another star.

## What I selected

The [selection](rimselect.py) reads the [Kepler catalog of Lissauer et al.](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt) with the checks in [chainlist.py](chainlist.py). I excluded the Kepler lists used for [inner companions](INSIDE.md), [multis](DAWN.md), [changing visibility](TURN.md), timing, orbital spacing and the earlier short list. Require a single entry with both leading status flags positive, no large timing flag under the prior rule, period above 0.46 and at most 5 days, depth below 2,800 ppm and duration between 0 and 15 hours. Also use the stellar limits in the code.

Compare the catalog duration to a central circular transit for the star's density with radius ratio approximated by the square root of the depth. Retain ratios from 0.85 to 1.13, treating values above one as central. This gives 171 fields. Select 128 by approximate sensitivity to another planet of fixed size at twice the period. Their median known period is 1.88 days and median estimated projected offset is 0.35 stellar radii. The estimates can be wrong due to eccentricity, dilution or stellar properties. The [archive check](rimcatalog.py) uses [128 cumulative entries](rimkois.csv), [97 nearby planet rows](rimplanets.csv) and [499 Kepler pipeline detections](rimtce.csv) from the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/).

## Decisions before opening the search data

1. Divide into four groups of 32. Require 13 or more long-cadence quarters. As in the [inward search](INSIDE.md), use quarters 1, 3 and 4 of each five in date order to search. Publish each group's predictions before retrieving quarters 2 and 5 to test them as two sets. The catalog can contain information from all dates.
2. [Mask the catalog transits](sunrise.py) and [search](rimscan.py) from 1.2 to 5 times their period, capped at 18 days. At each trial, scale the projected offset by the period ratio to the two-thirds power. Cap it at 0.82 stellar radii to allow departures from a common plane. Use the resulting circular crossing duration for that star. During coarse search, round to odd exposure counts and combine robust local averages in the two flux products. Require ten or more contributing cycles. Keep four separated dips and four brightenings. Allow integer ratios with the catalog period.
3. Refine the period and center using exposure-integrated boxes and flanking references. Recompute the predicted duration at every period, without optimizing it against the light curve. Both channels come from the same measurements. Use the weaker channel and limit the influence of any single quarter. Select a competing sinusoid outside each forecast's windows using the training data. Fit its amplitudes outside the windows in each quarter.
4. Apply the [same eligibility conditions](insidejudge.py) as in the inward search, including coarse score ≥5.2, refined ≥4.5, residual ≥3.5, at least five covered quarters and matching signs in both channels in at least 65% of covered quarters.
5. [Compare on withheld dates](rimjudge.py). Use the lesser of the pooled score and the weaker set's score plus two. Require ≥4.4, ≥3.5 after subtracting the wave, at least four covered quarters and 65% sign agreement. For 131,072 draws independently shift phase within every quarter, sharing the fractional rotation among all eight hypotheses in that quarter. Include both signs and ineligible periods in each maximum. Multiply the plus-one upper tail by 128 and require ≤0.05. This is a conditional noise comparison. Repeating stellar signals or a blend can pass. Check catalog coincidences separately.

## Reproduce

Use an empty directory, with the scripts on the Python path. Build phase109.cpp with C++17 and optimization as phase109. Run the selection with the catalog in lissauer.txt, or include --fetch. To use the stored predictions, the training and test commands retrieve separate products and record checksums. Run the following for group 1, changing the numeral for each additional group.

    python rimselect.py select --fetch
    python rimcatalog.py --gather
    python rimselect.py 1 train
    python rimscan.py 1
    python rimcatalog.py 1
    python rimselect.py 1 test
    python rimjudge.py 1

[The control procedure](rimcontrol.py) reuses the multi-planet data from DAWN in its working directory. Mask only the inner transit and look for the next known one. It uses the same train and test rules and matches forecasts to known timings only after scoring. The catalog lists and these archived measurements have been studied previously.

## Can the method find a real outer planet?

I applied the [control procedure](rimcontrol.py) to 72 earlier multi-object fields in which the inner transit meets the duration cut, the second is in range and at least 13 quarters are available. The known second objects have median depth 364 ppm. The control hides their times and periods during the search. A forecast matches if its drift over 1,400 days is below one catalog duration and its epoch is within 55% of a duration.

The search returned the second clock at 70 stars, declared it eligible at 69 and passed it at **63 of 72**. But among all passing predictions there were 79 dimmings matching any of the remaining catalog clocks, 93 further dimmings and 60 brightenings. Strong transits can give many aliases and can also land in the flanking reference windows. I would not describe any of these as new discoveries.

I then [removed every catalog transit](rimremove.py) including the known second planets. I tested all 576 original clocks again and ran the entire search again with the new masks. **Zero of the old predictions and zero of 576 freshly selected predictions passed.** This control demonstrates why source identification matters after a statistical pass. These 72 fields are a retrospective sensitivity check with known signals and provide no general estimate of the false discovery rate.

[Control stars](rimcontrol.csv) · [All predictions](rimdetail.csv) · [After masking](rimremove.csv)

## First 32 exterior searches

From 1,067,686 measurements in 322 files I selected 17 eligible dimmings and 31 eligible brightenings. KIC 5946568 gives both the strongest dimming at 7.10395 days and the strongest brightening at 7.13290 days, near twice the catalog period. KIC 5860347 at 8.02750 days and Kepler-93 at 15.87374 days are next in the dip ranking. The archive flags two other dimmings for coverage overlap with reported signal windows. Keep all 256 forecasts for the comparison using 121 and 93 files.

[Training files](rim01_train.csv) · [Split](rim01_index.csv) · [Predictions](rim01_pred.csv) · [Catalog screen](rim01_cross.csv)

**First comparison.** None of the 17 dip predictions or 31 brightening predictions passed. For the three leading dip periods above the weaker of the two flux scores was −0.30, −0.57 and +0.62, respectively. The same signals did not repeat in the 214 held quarters.

[Comparison files](rim01_test.csv) · [Results](rim01_score.csv) · [Quarter contributions](rim01_parts.csv)

## Second group

KIC 7891294 has just eight available files. The other 31 stars contribute 1,044,167 measurements in 311 training files and 210 reserved files. The 248 forecasts include 16 eligible dimmings and 41 eligible brightenings. No close or overlapping catalog matches were flagged. Strongest dip predictions are at 3.28587 days for KIC 9087580, 12.14027 days for Kepler-585 and 2.29578 days for Kepler-1531.

[Training files](rim02_train.csv) · [Split](rim02_index.csv) · [Predictions](rim02_pred.csv) · [Catalog screen](rim02_cross.csv)

**Second comparison.** The best combined score among 16 eligible dips was 2.55 at 2.27627 days for Kepler-536. Among 41 eligible brightenings the best reached 1.87. None passed. Of 213 files marked for comparison in the index, three belong to the excluded star. I corrected the corresponding sentence above. The two samples actually analyzed have 120 and 90 files.

[Comparison files](rim02_test.csv) · [Results](rim02_score.csv) · [Quarter contributions](rim02_parts.csv)

## Third group

Four stars have only 11 available quarters. The other 28 contribute 935,274 measurements in 275 files with 103 and 79 reserved. Out of 224 predictions, 15 dimmings and 31 brightenings pass the training cuts. Four predictions overlap archival signal windows.

The strongest three eligible dips all come from KIC 3660581, with an estimated temperature of 6825 K. Two periods of 8.32103 and 11.09500 days place the strongest sinusoid very near 2.163 cycles per day at harmonics 18 and 24. If this pattern repeats, test stellar oscillations before interpreting it as multiple planets.

[Training files](rim03_train.csv) · [Split](rim03_index.csv) · [Predictions](rim03_pred.csv) · [Catalog screen](rim03_cross.csv)

**Third comparison.** None of 15 eligible dips or 31 brightenings passed in 182 reserved files. The combined scores in KIC 3660581 at 8.32103 and 11.09500 days were −3.00 and +1.05. The highest combined dip score was 2.60 at 5.69296 days in that same star, falling to 1.43 after the sinusoid correction. The overlapping windows did not result in a pass.

[Comparison files](rim03_test.csv) · [Results](rim03_score.csv) · [Quarter contributions](rim03_parts.csv)

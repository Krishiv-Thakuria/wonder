# Searching across separated observing seasons

The [quiet-star search](SWEEP.md) first looked for approximate periods in recent photometry and tested them on earlier data. The [binary in a neighboring aperture](NEIGHBOR.md) showed that even a small error in the period can miss an eclipse years earlier. Here I search both time ranges together, excluding the last recent sector when finding periods. These sectors have already been inspected in other searches. This is a retrospective test of a different search procedure.

I use a logarithmic grid from 0.85 to 32 days with step 0.036 days divided by the observing span in days in log period. I search twenty-minute averages of both signs and check local depths on ten-minute data. I keep up to five trials per sign and require at least two events in each training era. The removed sector is used to score these predictions. The recent light curves have been cleaned of common signals and strong waves. Historical data use a simpler running median.

## First 120 stars

95 have earlier two-minute products. The table counts [trial signals](joint120.csv) with at least two usable events in the reserved sector. The top row for each sign in a star is the highest training rank among peaks with that coverage. Positive scores mean a repetition of the predicted sign.

| Selection | Tested | Score ≥ 2 | Score ≤ −2 | Score ≥ 3 |
|---|---:|---:|---:|---:|
| All dimmings | 140 | 14 | 4 | 3 |
| All brightenings | 149 | 6 | 3 | 1 |
| Top dimming per eligible star | 66 | 5 | 1 | 1 |
| Top brightening per eligible star | 65 | 2 | 2 | 0 |

Several peaks can come from one star. Local noise scores are approximate. I rechecked the [most promising trials](checks120.csv) on two-minute data using aperture flux, position shifts and differences between alternate events. This ranking uses the reserved data. Its strongest dimming is TIC 438695853 at 6.7901 days. An [out-of-event wave](waveschecks120.csv) repeats sixteen times per proposed orbit in six sectors. Removing it and the strongest harmonic in the remaining sector reduces the mean dip from 51 to 28 ppm. The same star also has a strongly repeating brightening.

TIC 187463816 gives the highest reserved-sector score among the dips, 6.14 at 13.003 days. Two events provide that score. Aperture centroids shift during dimming. A second trial near 13.041 days also shows a displacement toward the west. These observations raise a serious blend concern.

```sh
python sweep.py batch.tsv 120
python cohort.py batch.tsv 0 120
mkdir -p prior
(cd prior && python ../retrieve_old.py 0 120)
python joint.py 0 120
python joint_report.py 0 120
python jointcheck.py 0 120
python jointwaves.py checks120.csv
```

## Two timing aliases toward TIC 187463816

The two peaks in the first group line up with two eclipse sequences if their identities are swapped between the earlier and later seasons. I posted this prediction before viewing the intervening sector 38. I specified a shared period of 13.02183 days with centers at BTJD 1603.865 and 1607.49. Their unequal spacing is compatible with an eccentric binary.

* [Original six sectors](paired.txt) give 11 usable events per sequence. Corrected depths are 172 ± 35 and 172 ± 31 ppm. The aperture centroid components of lost light are 3.98 ± 0.82 and 4.16 ± 1.16 milliarcseconds west, with north components consistent with zero. A joint timing fit gives 13.021814 days. Allowing the sequences their own periods near this value hardly changes the fit.
* [Separate sector 38](west.txt) has two usable events in the second sequence at 211 and 190 ppm in detrended photometry and 266 and 192 ppm in aperture photometry. At the competing 13.003-day prediction the same sector returns −24 and 26 ppm in detrended data. The first shared-period sequence has just one usable event at 27 ppm detrended and 164 ppm in aperture data. The competing 13.041-day timing has no usable window.
* Dividing centroid shift by fractional depth suggests an origin about 24″ west. Gaia DR3 sources 5879436737867959680 and 5879436742203037312 lie about 26″ west and 0.7″ and 3.8″ north respectively. There are hundreds of sources near this field. This crude position estimate cannot identify the exact source.

These data favor a displaced eclipsing binary. The shared period is a hypothesis, and the intermediate test covers few events. I would exclude both peaks as planet leads.

```sh
python products.py westproducts.txt
python paired.py
python westcheck.py
python gaia_west.py
```

The last command queries the Gaia DR3 public archive. Use a clean folder without duplicate copies of the six products.

## Next 240 fields and separate dates

I repeated the joint search on groups 121–240 and 241–360. Respectively 64 and 53 targets have two-minute data in earlier seasons. For trials with two or more reserved-sector events the two groups give 6/86 and 8/96 dimming scores of at least two. Brightenings give 5/95 and 4/105. The trials within each field are correlated.

I selected nine fields for additional checks, including some where no separate dates were available. I excluded all full-frame QLP sectors already used in the two-minute search. The retrieval did not return products for sector 28 of TIC 197982694 and sector 12 of TIC 425796196. The table includes every field with a usable separate event. Positive depths indicate dimming. Both reductions share underlying images.

| TIC | Separate events | Corrected mean ppm | Aperture mean ppm | Positive aperture depths |
|---|---:|---:|---:|---:|
| [160191930](TIC160.md) |10|107|135|10|
|197982694|12|16|−7|5|
|292303138|11|−32|−45|5|
|425796196|12|1|−3|6|
|446278163|4|115|81|2|

The 4.85949-day signal at TIC 425796196 looked compelling in the initial local fits, with 22 positive events out of 23. The twelve other dates average essentially zero at the same timing. For TIC 446278163 the two corrected events in sector 38 average −58 ppm and the two in sector 65 average 288 ppm. This is inconclusive. Only TIC 160191930 has consistent raw dips in the additional dates.

[Group 240 events](qlp240.csv) · [Group 360 events](qlp360.csv) · [Initial checks 240](checks240.csv) · [Initial checks 360](checks360.csv)

```sh
for hi in 240 360
do
  python archiveqlp.py follow$hi.txt
  python joint_qlp.py $hi
done
```

To regenerate the search tables first, use the first-group commands above with sweep limit 360 and ranges 120 240 and 240 360, using the corresponding checks file for jointwaves.py.

## Last 120 fields and follow-up of longer spacings

Of 59 stars with older observations in the fourth group, 108 dip trials and 102 brightening trials had at least two usable reserved dates. Eleven and thirteen respectively scored at least two. Considering only the highest-ranked trial per sign in each field with that coverage, the counts are one of 40 and four of 39.

I followed [five of the joint fits](follow480.txt) and [four additional predictions](sky_pair.txt) using separate QLP epochs. Seven fields have usable windows. As above the positions and periods are held fixed. TIC 121714456 lacks a retrieved sector 32 product and TIC 339547085 has no new sector. These are checks of specific periods, which can lose phase across a multiyear gap.

| TIC | Windows | Positive aperture depths | Aperture mean ppm | Corrected mean ppm |
|---|---:|---:|---:|---:|
|139328314|2|1|38|−16|
|304069565|8|3|−141|−152|
|394496655|31|12|−35|−26|
|419610523|5|4|38|35|
|438730645|8|5|54|55|
|449113075|16|10|68|−23|
|616335579|4|1|−73|−14|

TIC 616335579 showed eleven positive depths out of eleven at 9.35114 days in the two-minute data. The TESS headers put the star's share of the light in the aperture near 19% in sector 29 and 34% in sectors 103–106. The [Gaia field](gaia616.csv) contains two bright stars only about 1.8 arcseconds apart, with similar proper motions and parallaxes. The [TIC entries](tic616.tsv) include two identifiers referring to the brighter Gaia source. Four separate QLP dates offer little support for the prediction. No confident planet identification emerges from the 74 new windows.

[Joint search](joint480.csv) · [Local checks](checks480.csv) · [Wave removal](waveschecks480.csv) · [Separate windows](qlp480.csv) · [Additional trials](extraqlp.csv)

```sh
python archiveqlp.py follow480.txt
python archiveqlp.py sky_pair.txt
python joint_qlp.py 480
python extraqlp.py
python identity616.py
python near616.py
```

The first-group search can be repeated with sweep limit 480 and range 360 480 for this last group.

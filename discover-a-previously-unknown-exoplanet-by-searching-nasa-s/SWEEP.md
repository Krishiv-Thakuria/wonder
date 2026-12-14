# Search outside the recent trigger list

The fixed [input list](batch.tsv) contains 480 stars with at least four qualifying sectors, sampled from 1,395 eligible stars and ordered by estimated noise. Selection in quiet.py uses SPOC noise estimates and light curve lists from sectors 98–109. It excludes exact TIC matches from our ExoFOP, composite planet and recent single-sector threshold crossing lists. The list could still include previously reported objects. Columns give TIC, median two-hour noise, median TESS magnitude and a comma-separated product list.

## First 72 stars

Run in the challenge folder with README dependencies. This downloads about 550 MB. Use a clean directory without other light curves for these targets.

```sh
python sweep.py batch.tsv 72
python vetquiet.py batch.tsv 72
python waves.py
```

The search reserves each last sector, folds binned ten-minute photometry from the others on periods from 1.25 to 30 days, then measures the six strongest separated predictions in the reserved sector. The .out fields are TIC, period, epoch, duration, BLS score, followed by count, depth and white-noise score for training, reserved and all-sector half-phase windows. Times are in days and depths in ppm. The held sector contributes to the initial noise selection. Ranking uses held scores, so fresh verification is necessary.

[First 72 results](first72.csv) includes 61 peaks after basic coverage, duration and positive test-score cuts plus local baseline checks. Train, test and half use approximate white noise. Stat and rawstat divide mean local depth by its standard error across events in corrected and raw aperture flux. Weak is the lowest corrected statistic dropping one event. Valid and held describe usable local windows and mean depth in the reserved sector. Multiple peaks can arise from a single variable star.

Several apparently strong repetitions fail a simple isolation check. TIC 166713554 shows a wave near six times the frequency of its proposed 7.04-day orbit. TIC 65324756 shows a wave near seven times that of its 4.52-day orbit. Both waves are visible with the predicted dips excluded. TIC 241528192 has a wave near 35 times its proposed orbital frequency and a strong brightening halfway between predicted dips. These patterns make all three poor planet leads. They motivate modeling variability and testing older data.

## Paired sign test on the first 120

I aligned light curves by detector cadence, discarded intervals lacking coverage and intervals with extreme median deviations across stars, and fitted an ensemble reference excluding each target. I removed up to ten prominent Fourier modes per sector, using clipped flux to reduce sensitivity to large excursions. The code then searches the entire recent interval twice, once for dips and once for brightenings, with identical duration and period limits. No recent sector is reserved in this test.

The ranking takes the minimum of the box score, a locally baselined score and the event mean divided by its observed standard error. It subtracts a penalty for a strong half-phase excursion. The rank is a comparison statistic. It has no calibrated probability interpretation.

| Rank at least | Dim peaks | Bright peaks |
|---|---:|---:|
| 4 | 180 | 185 |
| 5 | 40 | 44 |
| 6 | 2 | 4 |
| 7 | 0 | 0 |

The two top dim peaks, TIC 455077230 and TIC 71150631, do not stand apart from the controls. [All ranked peaks](cohort120.csv) include multiple peaks per star. To reproduce from the fixed input list, run in the challenge folder with README dependencies.

```sh
python sweep.py batch.tsv 120
python cohort.py batch.tsv 0 120
python recurrence.py batch.tsv 0 120 group
```

[Earlier products](oldfiles.txt) lists 682 available two-minute files from sectors 1–97 for members of the entire sample. The index comes from running older.py with batch.tsv in a separate folder. Many targets lack earlier coverage.

## First historical check and second group

Of the peaks with rank at least three in the first group, 324 dim and 334 bright predictions have two or more historical windows. At the exact recent periods and epochs, two dim and two bright predictions have historical local scores at least three. None of the six predictions with recent rank at least six achieved a historical score of two. Lower-ranked signals toward TIC 42748763 and TIC 144651951 merit further checks. The former's nominal stellar radius is implausible for this short orbit. The trial counts include correlated harmonics. [Historical results](prior120.csv) use zero placeholders when there is insufficient coverage.

In the [second 120 stars](cohort240.csv) I find seven dim and three bright peaks at rank six or higher. One of each exceeds seven. The strongest dim peak toward TIC 381614400 is at 0.738615 days and needs separate vetting for variability and blends.

From a clean checkout with README dependencies, recreate the first group with the commands above, then run

```sh
mkdir -p prior
(cd prior && python ../retrieve_old.py 0 120 && python ../recurrence.py ../batch.tsv 0 120 ../group ../oldfiles.txt)
python sweep.py batch.tsv 240
python cohort.py batch.tsv 120 240
python recurrence.py batch.tsv 120 240 group
```

## Cross-checking weaker recurrences

The QLP series cover several of the same epochs as the two-minute data. I label those as overlap in otherqlp.py. At unchanged timing, the separate sector 65 series toward TIC 400701350 gives −23 ± 21 ppm across four windows, and the separate sector 12 toward TIC 42748763 gives 32 ± 30 ppm across fifteen. Neither is persuasive. TIC 144651951 has only overlapping sector 4 photometry in the retrieved QLP files. Its sector 31 file returned HTTP 404.

See also [the HIP 82633 lead](HIP.md) and [the displaced signal in the second group](RAPID.md).

```sh
python archiveqlp.py othersky.txt
python otherqlp.py
```

## Second group, historical scoring

[Older measurements for stars 121–240](prior240.csv) include 249 dim predictions and 275 bright ones with at least two historical windows. An apparent match on TIC 139829027 at 8.454 days has only 1 ± 28 ppm in the newer point-corrected local fits, a warning about preprocessing. TIC 343403758 shows broad variability across most of its 3.806-day cycle. Two more leads were checked against full-frame dates beyond the historical two-minute data.

* TIC 220347064 at 4.70483 days gives 12 ± 70 and −5 ± 36 ppm in QLP sectors 27 and 67. The standard sector 94 product was unavailable.
* TIC 123320241 at 17.66487 days has only two additional usable windows, both in sector 3. The detrended mean is 46 ppm, well below the recent search depth of about 130 ppm. Sector 30 has no usable window under these cuts. The small number of events and multiple trial periods prevent a strong inference.

```sh
python sweep.py batch.tsv 240
python cohort.py batch.tsv 120 240
mkdir -p prior
(cd prior && python ../retrieve_old.py 120 240 && python ../recurrence.py ../batch.tsv 120 240 ../group ../oldfiles.txt)
python archiveqlp.py nextsky.txt
python otherqlp.py --second
python checksecond.py
```

## Stars 241–360

There are 506 dimming peaks and 483 brightening peaks at rank three or higher. Of these, [150 dimmings and 175 brightenings](prior360.csv) have three or more usable historical windows. The highest minimum of historical local and event-scatter scores is 2.60 for dips versus 2.48 for brightenings. [A separate period adjustment](NEIGHBOR.md) identifies one contaminating binary outside this fixed-timing comparison.

I checked [four tentative matches](thirdmotion.txt) at two-minute cadence. TIC 1312638 has 11 recent windows at 9.03518645 days averaging 164 ± 36 ppm, but substantial variability outside those windows changes from sector to sector. The three sector 5 windows average 150 ± 51 ppm in corrected flux and 17 ± 56 in raw flux. [Two newly checked windows](earlier360.txt) from QLP sector 32 have a mean of 90 ± 31 ppm in detrended flux and 57 ± 51 in raw flux. Errors from two events are highly uncertain. Sector 31 has no standard QLP file and its cutout is on the detector margin, with first physical column 18 and no usable star. For TIC 407576047 the independent sector 39 and 93 means are 42 ± 92 and −25 ± 81 ppm. I would keep neither as a strong candidate.

```sh
python sweep.py batch.tsv 360
python cohort.py batch.tsv 240 360
mkdir -p prior
(cd prior && python ../retrieve_old.py 240 360 && python ../recurrence.py ../batch.tsv 240 360 ../group ../oldfiles.txt)
python thirdmotion.py
python archiveqlp.py next360.txt
python otherqlp.py --third
python sector31.py
```

## Stars 361–480

Of 1,381 [ranked trial peaks](cohort480.csv), 466 dips and 439 brightenings pass rank three. Of those, [193 dips and 191 brightenings](prior480.csv) have at least three historical windows. No dip scores three by both historical measures, while one brightening does. The highest dip at TIC 339547085 reaches 2.44 at 1.8826 days. A brightening in the same star scores 4.08 at 1.2027 days.

Across all 480 stars the [local checks](vetted480.csv) include 436 trials in 269 fields. TIC 449113075 at 6.0830 days shows 12 of 12 dips averaging 363 ppm. The half-cycle signal and competing 9.17-day brightening merit caution. No older two-minute files were available for this field in our list. See also the [longer-period search](LONG.md) and [sensitivity measurements](RECOVERY.md).

```sh
python sweep.py batch.tsv 480
python vetquiet.py batch.tsv 480
python cohort.py batch.tsv 360 480
python recurrence.py batch.tsv 360 480 group
mkdir -p prior
(cd prior && python ../retrieve_old.py 360 480 && python ../recurrence.py ../batch.tsv 360 480 ../group ../oldfiles.txt)
```

The two ranked.csv outputs correspond to cohort480.csv and prior480.csv.

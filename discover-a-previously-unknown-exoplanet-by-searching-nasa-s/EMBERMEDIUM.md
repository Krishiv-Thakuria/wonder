# A fast transit search of 712 fainter targets

At TESS magnitudes from 15 up to 16, I measured **63,091,219 samples** in the latest 20-second visit to each of 712 candidate white dwarfs. After retrying interrupted transfers, all files in this group were represented. The [survey criteria](EMBER.md) selected **111 dimming and 91 brightening predictions across 31 fields** from 11,392 ranked proposals. The [event center procedure](EMBERTIME.md) added no further periods. All original predictions remain in the [locked table](emberlocked_medium.csv).

These clocks include the known [eclipsing pair of white dwarfs J2102−4145](https://iopscience.iop.org/article/10.3847/1538-4357/acd187/meta) at TIC 115013365. Its strongest dimming in sector 105 has a period of 0.2004147 days, about twice the [published binary period](https://eprints.whiterose.ac.uk/id/eprint/222498/1/aa48564-23.pdf#page=3). I also checked [several other training signals](CINDER.md), including contamination of TIC 402365398 by a brighter neighbor. Repetition in another observing season can strengthen a stellar explanation.

## Reconstruct the training table

Place the [index](ember_medium_parts.csv) and [first](ember_medium_part01.csv.gz), [second](ember_medium_part02.csv.gz) and [third](ember_medium_part03.csv.gz) parts in the comparison directory. The rebuilt CSV has SHA-256 `cd8b103267dceac7e7390382cb087da51f17ca82ed9648ac6c20bb352e7ed5f6`.

    python emberpack.py unpack ember_medium
    python emberaudit.py medium

To regenerate from the telescope files use the [training instructions](EMBER.md) for medium, followed by `python emberclock.py medium`. The schedule for the comparison is the earliest visit per field in [the original plan](emberplan.csv). After publishing the predictions run the following with the randomization program compiled.

    python embertest.py medium
    python embertest.py medium --both
    python emberaudit.py medium --held

The two forecast lists came out identical here. Repeating the analysis of those same files under both labels is a consistency check. It provides no additional observations.

## Earlier visits

Of 202 predictions across 31 fields, **75 dimmings and 45 brightenings** passed the timing and strength checks. All 120 are concentrated in 14 fields. The two methods yielded byte-identical results and event tables. I count these once.

* Three fields account for 47 passes. For each visit I excluded all the matching windows and their immediate surroundings. I fit eight sinusoids between 45 and 600 cycles per day using only the remaining data. The dominant periods were 618 seconds in TIC 101014997, 447 seconds in TIC 153708460 and 541 seconds in TIC 58285090. In the earlier data the largest score for each fell from 9.10, 9.96 and 11.31 to 3.12, 3.49 and 3.57. All fell below the 6.4 screen. I kept the original timing choices, without optimizing them again. In the same test the known transiting planet WD 1856 b went from 12.95 to 13.03 in the search visit and 15.91 to 15.94 in the earlier one. This is a useful counterexample, though it only tests one planet.
* In [four fields with broad variability](EMBERWHERE.md), the largest change in light lies away from the target. [Other large variations](CINDER.md) include a distant eclipse, changes too deep for the white dwarf alone, and V455 And. TIC 86408822 is [WZ Sagittae](EMBEROUTSIDE.md). These fields provide no convincing new planetary signal.
* TIC 115013365 shows the genuine eclipses of [two white dwarfs](ASHES.md). A separate search for transits across the moving stars yielded no repeatable third body.

[Comparison scores](embertest_medium.csv) · [Sinusoid test](emberpeel.py) · [Scores](emberpeel.csv) · [Fitted frequencies](emberpeelmodes.csv)

The [event index](embertrace_medium_parts.csv) contains checksums for [1](embertrace_medium_part01.csv.gz), [2](embertrace_medium_part02.csv.gz), [3](embertrace_medium_part03.csv.gz) and [4](embertrace_medium_part04.csv.gz). Use `python emberpack.py unpack embertrace_medium` to reassemble all 17,129 event records. If auditing directly from the published files, duplicate the scores and event CSVs as embertest_both_medium.csv and embertrace_both_medium.csv before running the held audit. With the original telescope files available run `python emberpeel.py`.

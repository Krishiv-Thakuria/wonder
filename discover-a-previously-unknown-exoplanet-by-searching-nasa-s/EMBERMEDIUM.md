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

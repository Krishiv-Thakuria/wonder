# Can the next three TESS signals predict more dates?

The [30-field test](PLANEHOLD.md) recovered a reported signal in TOI-4572 and a known trigger in TOI-1208. I took the next three strongest dimming predictions outside those systems. They missed the original threshold. The first two were also the highest training choices on their stars. This is a follow-up on that selection.

| Star | Frozen period in days | Width in minutes | Additional sectors listed by TESSCut |
|---|---:|---:|---|
| TOI-1347 | 3.591826734 | 54.72 | 18, 48, 81 |
| TOI-4156 | 1.177357113 | 129.60 | 14, 15, 19, 26, 40, 41 |
| TOI-4567 | 3.319348420 | 54.72 | 5, 8, 10, 32 |

I subtracted all training and test sector numbers from the [TESSCut](https://mast.stsci.edu/tesscut/) footprints. These [13 opportunities](planeextra.csv) may land near detector gaps. TESS full-frame observations on those dates can be as sparse as one image per 30 minutes, giving very few points in a transit. The [QLP products](https://archive.stsci.edu/hlsp/qlp) on those dates have yet to be tested here.

## Fixed comparison

In each available sector use corrected and raw flux with quality zero. Mask the recorded catalog transits. At the unchanged phase, period and width fit an exposure-averaged box and a local line with at least three baseline points on either side. Require integrated coverage of 45% of the crossing. Use a window on either side extending 2.8 widths or five exposure intervals, whichever is larger.

For each product take the average depth after deleting its deepest event and divide by the standard error across the original event depths. Use the smaller score. Require at least five measured events with four positive in both products across two or more sectors, a score of three, and a plus-one upper-tail fraction no greater than 0.05 after multiplying by three. Compare with 4,096 draws of independent phase shifts per sector. The two products share photons. These tests assess repeatability only.

The noiseless check recovers the imposed ±347.5 ppm at all 24 paired windows with a sloped baseline across three cadences. Run

    python planexscore.py --test

To query the footprint again run planeextra.py. To apply the fixed table first fetch and then score.

    python planeextra.py --fetch
    python planexscore.py

## The first check on additional dates

Seven [QLP files](planexfiles.csv) give 11,216 usable measurements after masking. The [102 crossings](planexevents.csv) include 53 that dim in both versions of the photometry. Neither tested signal [passes](planexresult.csv).

| Star | Usable sectors | Measured windows | Both positive | Corrected depth (ppm) | Raw depth (ppm) | Weaker score | Shifts at least as strong |
|---|---:|---:|---:|---:|---:|---:|---:|
| TOI-1347 | 0 | — | — | — | — | — | — |
| TOI-4156 | 6 | 97 | 51 | 38 ± 83 | 113 ± 42 | 0.24 | 544 / 4,096 |
| TOI-4567 | 1 | 5 | 2 | −287 ± 359 | −280 ± 349 | −1.49 | 1,283 / 4,096 |

TOI-4156 has a hint of a dip in raw flux. Corrected flux gives little support, and many shifted predictions fare at least as well. TOI-4567 lacks even the required number of sectors. Missing files provide no evidence either way for TOI-1347. These observations cannot exclude shallow planets. For an offline replay the [masked flux table](planexdata.csv.gz) replaces the download step.

## Where did the six missing pointings land?

For each footprint I used [tess-point](https://pypi.org/project/tess-point/) to predict the [pixel position](planemap.csv) **before** it discards off-chip targets. Its checks require a column between 44 and 2093 and row between 0 and 2049 in the calibrated image. A negative margin means the predicted center lies outside those limits.

All seven sectors with QLP files put the star at least 131 pixels inside. All six missing ones put it outside. As a check I downloaded the six 13×13 pixel image sequences and used the [TESSCut image headers](planeedges.csv) to compute the position on the detector. Their reference positions fall 2.5 to 39.7 pixels outside the same bounds. The median flux within the central 5×5 pixels is within 0.03 electrons per second of zero in each case. Sector 8 on TOI-4567 does include a few illuminated columns near the edge of the cutout, so some light from the wings of the stellar image may still be present. I do not treat those columns as normal observations of the star.

    pip install tess-point==0.9.5.post1
    python planemap.py
    python planeedge.py

The last command downloads the six image sequences. The position check does not depend on that download.

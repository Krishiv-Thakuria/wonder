# A nearby eclipsing binary explains the dips at TIC 294883738

![Gaia photometry phased using only TESS timing](neighbor.png)

Among [stars 241–360](cohort360.csv) in the [quiet sample](SWEEP.md), TIC 294883738 showed 28 positive windows out of 32 at 2.17460628 days. A local fit with pointing terms on the original light curves gives a 167 ± 21 ppm dip. The lost light is displaced eastward by 2.69 ± 0.53 milliarcseconds in the aperture centroid and northward by 1.14 ± 0.56 milliarcseconds. Dividing by fractional depth suggests a source about 16″ east and 7″ north if aperture losses are small.

**The first prediction failed.** I posted the recent timing before checking older full-frame measurements. The 55 usable historical windows give −20 ± 29 ppm. The earliest observations show apparent brightenings and the last two sectors show dimmings. Keeping the recent center and width fixed, I searched 901 periods within 0.0009 days of the original timing. The older measurements peak at 2.17472428 days with a box depth of 173 ppm. The historical data now contribute to this estimate. [Measurements and search output](thirdphase.txt).

**An independent telescope resolves the source.** Gaia DR3 5810313912164257664 is 18.62″ east and 6.97″ north. Its [binary catalog entry](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/358/veb&Source=5810313912164257664) gives 9.999499 days. Checking only catalog periods would have missed it. I applied the revised TESS prediction directly to [individual Gaia G measurements](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/epphot&Source=5810313912164257664) using the archive time origin. Of 72 numeric magnitudes, the five faintest are precisely the five within 90 minutes of predicted minima. They come from three cycles. Two are flagged by Gaia, including the only measurement in the third cycle. The deepest unflagged drop corresponds to about 42% of the neighbor's usual light. Only 154 of 20,000 alternative phases put all five points in this window. That fraction is descriptive because I inspected the offsets before picking the window. [Individual times and flags](resolved.txt).

This combination of position, timing and eclipse depth strongly favors contamination. The precise binary orbital period may be a multiple of the dip spacing. I would exclude this signal from a planet list.

I also tested TIC 456957553 at 2.87594529 days. Earlier detrended observations give 62 ± 28 ppm over 30 windows, raw flux 33 ± 31 ppm. Period adjustments yield comparable dimming and brightening peaks. Strong additional harmonics and motion of the aperture centroid warrant caution.

## Reproduce

```sh
python products.py thirdproducts.txt
python archiveqlp.py thirdsky.txt
python phase_drift.py
python resolved.py
```

The first two steps retrieve the eight recent and nine earlier light curves. To regenerate the full cohort ranking, use `python sweep.py batch.tsv 360 && python cohort.py batch.tsv 240 360 && python recurrence.py batch.tsv 240 360 group` in a separate checkout.

## Pixel sensitivity

I also fitted shifted copies of the median target image to local in-event minus out-of-event deficits, including pointing terms and a free sky level. Four [individual sector estimates](difference.txt) scatter considerably. The mean is 7.3 ± 7.5″ east, 12.7 ± 8.3″ north, with errors from the sector scatter. This check by itself cannot choose between the two sources. It reinforces the need for the separately resolved Gaia measurements above. Run `python difference.py` for four additional TESS pixel downloads.

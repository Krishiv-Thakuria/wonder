# 16 Cygni A has more Kepler observations than its ordinary identifier suggests

The [Keck velocity survey](LEGRESULT.md) left a weak 10.64705-day prediction for [16 Cygni A, KIC 12069424](https://simbad.harvard.edu/simbad/sim-id?Ident=KIC+12069424). At 119 Keck nights it has amplitude 1.424 m/s. At 156 separate APF nights the fitted factor is 0.594 and the signed score 2.286. **It failed the locked velocity test.** 61,400 of 65,536 survey maxima reach at least that high. This is an exploratory photometric follow-up of a bright star, not a planet identification.

## Where to look

The regular Kepler identifier gives four long-cadence quarters. The [archive manual, section 2.2.1](https://archive.stsci.edu/kepler/manuals/Archive_Manual_SOC9_3final.pdf#page=15) describes special apertures. [Published work on the pair](https://academic.oup.com/mnras/article/446/3/2959/2893058) discusses saturation and custom photometry. I queried MAST around the recorded sky position and selected Kepler long-cadence records within one arcsecond of the pointing for A. This gives [26 files over 16 quarters](cygmatch.csv), including three products per quarter in Q6–10. These are repeated times. The corresponding [TESS target](files186.txt) is TIC 27533341 with twelve two-minute sectors. The companion 16 Cygni B is about 40 arcseconds away and has its own observations.

## Before reading either set of light curves

Use the same local circular velocity model as for HD 156668, centered on Keck rank three. Here I limit the local fit to ±0.009 days. The [combined solution](cygtime.csv) gives 10.645787 days and a possible inferior conjunction at BJD 2459501.667 with about a day of local timing scatter. With these stellar parameters the central duration would be about 5.1 hours. Test Kepler and TESS separately at each instrument-independent timing prediction, including the [local variations](cygbank.csv). Assess both dimmings and brightenings. Allow 0.09, 0.12, 0.16 and 0.212 day widths. At each timing use only one value per exposure. For repeated apertures diagnose delivered flux, quality flags, missing pixels and the precision of the flux sum before choosing how to measure the star.

The primary comparison is a coherent dip across missions. Require three usable events in two different observing blocks per mission and a weaker mission score of at least 3.5. Compare the largest weaker score over both signs and all timings and widths with 8,192 randomizations that shift the prediction by an independent fraction of a cycle in each quarter or sector. Require a plus-one tail fraction below 0.01. Check any leading signal against alternative baselines, each observing season and the other star. Keep other period searches separate from this comparison.

    python -c 'from legtime import fit; fit("186408","cyg",.009)'

The bank SHA-256 is cb64f59be5c3937a026478a09a9e82948925e1588373e35a0f845cbab9aacff7. To refresh the Kepler file list from MAST, run `python cygdata.py --select`. To retrieve those files run `python cygdata.py`.

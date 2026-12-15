# TESS forecasts on 30 systems with multiple small planet signals

I searched [525 training sectors](planefiles_train.csv) containing 8,313,099 time samples and locked [360 predictions](planepred.csv), six dimmings and six brightenings per star. **The 265 reserved sectors remain unopened.** The catalog comparison includes public summaries which can use those sectors. It does not change the predictions or scoring.

## Does the search find known transits?

In a separate [control search](planecontroltrain.csv) I allowed one known set of transits back into the data per field. TOI-6690 had no eligible target inside the period range. Each field contributed twelve forecasts and the 348 total controls included 26,486 windows. A top dip counts as an exact recovery with a period match within 0.2% and at least 80% of centers within half a catalog duration. [Results](planematch.csv) follow.

* 26 of 29 fields recover the designated signal as the first dip.
* TOI-213.01 appears at half its period. The five aligned events have median corrected depth 1,066 ppm and the other six just 141 ppm. TOI-2103.02 appears at twice its period and all seven crossings coincide.
* For TOI-5738.01 the 0.768104-day prediction differs from the listed 0.768203 days by less than nine seconds, but only 190 of 530 windows align. This is a warning that an inaccurate catalog mask can leak into a search.

## Prior alerts

I verified all 134 [TESS pipeline tables](ledger109.csv) by hash and extracted [406 entries](planetce.csv) for the 30 targets. The [comparison](planepredtce.csv) uses timing agreement over BTJD 1300–4080 with small-integer aliases allowed. A separate proximity flag looks for a catalog epoch near any predicted crossing and a low-order period ratio within 0.2%.

One of the 180 dimmings has a full match. The second dip on TIC 273985865 at 29.619718 days is consistent with the 29.619-day trigger in the sectors 1–96 table, so it cannot qualify as unreported in this exercise. A brightening on TIC 38510224 has only a local coincidence near a 5:4 period ratio. These tests do not establish novelty elsewhere.

The [training scores](planetrain.csv) use 22,898 windows. The best weaker quadratic dip score is 6.381 at 1.827460 days on TIC 287139872. A leading rise scores 6.256. These are selected maxima. The test retains every forecast and uses the [published rules](PLANE.md), including 16,384 randomizations and a correction for 30 fields.

SHA-256 of planepred.csv

    8f197dcd09dcb00aa2c9a8d4261d63b5077acacefdf03e5b70fc848ab06610dc

## Reproduction

Run `python planeaudit.py && python planetce.py` from this directory. The offline audit uses compressed [survey](planetrainevents.csv.gz) and [control](planecontroltrainevents.csv.gz) windows, the selected fields and file manifest. It checks scores in both reductions, both baselines, timing, coverage and the omission of each sector. To rebuild from the source, compile both C++ programs as in PLANE.md, then run

    python planesample.py train
    python planescan.py
    python planeeval.py
    python planeeval.py --controls
    python planematch.py
    python planetce.py --extract
    python planetce.py
    python planeaudit.py --pack

Use the published predictions for the exact future test. Recompilation or archive changes can affect tied or very close peaks.

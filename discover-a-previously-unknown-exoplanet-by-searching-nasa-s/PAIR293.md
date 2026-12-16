# Why the strongest period in group seven is three times too long

The field of TIC 293954660 contains two eclipse sequences. [Planet Hunters TESS, table 2](https://arxiv.org/pdf/2011.13944#page=17) already lists both, with periods near 2.814 and 4.904 days. It identifies a blend. The search in [group seven](PAIRHUNT.md) rejects periods below five days, so it can favor multiples of the short periods that are still present in the flux.

After excluding the 2.813665-day binary eclipses, the strongest fixed-position predictions in training are at 14.71478, 19.61943 and 29.43080 days. I searched only 4.88 through 4.93 days in the seven training visits with a box model using raw aperture light after the binary correction. I found [a 4.904960-day period with center BTJD 1739.72991](pair293clock.csv). Both the period and center agree with the second published eclipse. The three predictions are its third, fourth and sixth multiples.

I learned the [average profile](pair293template.csv) in the two flux products from those visits. Subtracting this profile and repeating the binary correction brings the strongest fixed-position score down from 63.17 to 11.06. Removing all observations within 0.15 days of these eclipse centers leaves none of the ten scored cycles for the strongest prediction. A negative sentinel of −1000 means insufficient support. The strongest moving-star prediction on the equal-star grid at 19.62047 days also drops from 30.84 to 0.60 under this cut.

[Scores with and without these eclipses](pair293train.csv) · [Code](pair293.py)

The same field helps explain an earlier false positive. In [TOI-1430](EXTRA54.md), a separate nearby star, the 2.814-day signal disappeared when we measured changes in the fainter pixels and removed their contribution. [The GAPS analysis, section 2](https://art.torvergata.it/retrieve/ebe87492-ed07-44d3-a139-1ce24c888acb/271-2025-A%26amp%3BA-693-A32.pdf#page=2) identifies TIC 293954660 as a source of contamination of the background in the TOI-1430 field.

Run pair293.py using the working files from group seven. With --held it learns the same profile from training only and compares the saved hypotheses in the remaining visits. The held comparison is a diagnostic of a known signal.

## Independent visits

In the comparison data, all eight nominal passes in this group are multiples of the 4.90496-day eclipses. Correcting the light with the training profile alone reduces the largest from 37.34 to 8.34. This leaves a measurable discrepancy. Excluding the eclipse windows altogether removes all four cycles from the leading prediction. Four of the eight passers now lack support and the other four score below zero. These eclipses account for the apparent recovery.

[All 80 tests](pair293test.csv) · [Eclipse profile on new data](pair293check.csv)

    python pair293.py --held

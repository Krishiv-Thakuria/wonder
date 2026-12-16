# Fresh comparison apertures near CM Draconis

Two [previous comparison stars](CMCONTROL.md) have an unusual number of lows at the predicted transit times. I chose twelve closer stars from the [MIT two-minute target lists](https://tess.mit.edu/public/target_lists/target_lists.html) before retrieving their brightness values. The question is whether a shared detector feature might have influenced selection of the planet signal. These stars use the same spacecraft exposures and do not constitute independent validation of a planet.

## Fixed comparison

* Use the closest twelve by average approximate angular separation, 0.15 to 3 degrees away, with TESS magnitudes between 8.5 and 12, on the same detector for at least ten of the 14 visits. Exclude the earlier comparison stars. The [136 files](cmcloserlist.csv) cover all 14 visits, with 4 to 12 possible comparisons per visit.
* Measure the aperture losses using the binary's exposure numbers and the same local detrending and original short-pair geometry as before. Move by whole binary periods for comparison. Include an aperture at a crossing only with data at the forecast and at least five other shifts. Require three apertures per crossing, five shared shifts per visit and ten usable visits overall.
* Keep both crossings and all stars together when resampling a sector. Include the actual dates and 65,536 draws. Three statistics measure the field effect. Use the average across crossings of the median comparison loss, the total number of deepest losses across comparison stars, and the second highest count for any star. As in the previous analysis, the deepest loss refers to all usable shifts for the individual star at that crossing. Only shared shifts are eligible as trial dates.
* Flag a possible shared effect if any upper tail is at most 0.05 divided by three. Show individual visits, especially sectors 56 and 79, descriptively. Report the target deficits after subtracting the comparison median. This only tests the stated shift assumption and these three features. A negative result would leave open effects limited to certain apertures or times.

[Selection](cmcloser.py) · [MIT tables and hashes](cmclosermanifest.csv) · [Measurement and tests](cmclosetest.py)

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmclosetest.py

To regenerate the list, first run `python files109.py` and `python cmcloser.py`.

## Results

None of the three [preselected checks](https://github.com/Krishiv-Thakuria/wonder/blob/7fb013273c791ffe08db5aca47b366c70556f675/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMCLOSER.md) flagged a shared effect. All 28 short events in CM Dra still show a loss after subtracting the comparison median. Remaining losses range from 662 to 3,401 parts per million with median 1,403. CM Dra has the largest raw loss in 15 of 28 comparisons. The other stars show considerable scatter.

| Field statistic | Observed | Shift mean | Upper tail |
|---|---:|---:|---:|
| Mean of comparison medians, ppm | 24.0 | 1.6 | 0.158 |
| Total deepest losses | 18 | 17.1 | 0.446 |
| Second highest count | 3 | 2.72 | 0.599 |

In sector 56, the comparison medians were −17 and −48 ppm. In sector 79 both medians were positive (160 and 136 ppm), leaving losses of 1,308 and 2,175 ppm in CM Dra. The closer sample weakens the case for a consistent shared signal but leaves room for contamination in particular visits. These comparisons share the same detector and the same observing times.

[136 input checksums](cmclosefiles.csv) · [All sampled shifts](cmclosescores.csv) · [Crossings](cmcloseevents.csv) · [Star counts](cmcloseranks.csv) · [Three tests](cmcloseresults.csv)

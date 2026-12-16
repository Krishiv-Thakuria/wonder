# Do other stars dim when CM Draconis does?

**The short dips are strongest at CM Draconis, but two other stars show an unusual number of coincident lows.** Subtracting the median comparison signal leaves all 28 short dips positive. This matters because a recurring change in the telescope could produce an apparent signal in many stars. A weaker shared signal could help select which dates stand out, even if it cannot explain the full effect.

![Measured loss at the two crossings for every short pair, alongside comparison measurements](cmcontrol.png)

Blue shading marks the separate sector 56 test. Orange shading marks the second crossing in sector 79, where all seven other apertures dimmed too. The larger numbers here can be sensitive to nearby flares and the local trend.

## Simultaneous measurements

I used the [original fitted path](CMORBIT.md) on its 13 short pairs plus the [sector 56 pair](CMRESERVE.md). These data have already contributed to model fitting or evaluation. This comparison does not turn them into fresh predictions.

I selected 132 public two-minute TESS light curves from the existing search cache with the same sector, camera and CCD and angular separation greater than 0.08°. They cover 16 other stars between 2.7 and 11.4 degrees from CM Draconis. I aligned exact spacecraft exposure numbers, used the same eclipse mask for every star, fitted a clipped line on each side of the predicted dips and measured the mean deficit when the projected loss exceeded 800 parts per million (ppm).

| Statistic over 28 windows | Aperture | Pipeline corrected |
|---|---:|---:|
| Median loss at CM Dra, ppm | 1,358 | 1,405 |
| Median of the exposure-by-exposure comparison signal, ppm | 36 | 10 |
| Median loss after subtracting the comparison, ppm | 1,383 | 1,414 |
| Times CM Dra has the largest loss | 26 | 26 |
| Dips still positive after subtraction | 28 | 28 |

In sector 56 the first and second aperture deficits after comparison were 1,247 and 1,029 ppm. In sector 79 the **second** window had a much larger simultaneous comparison signal of 398 ppm. The target deficit was 2,311 ppm before subtraction and 1,912 afterward. The two cases where another aperture dropped more than CM Dra were the first crossing in sector 56 and the second in sector 86, both involving TIC 198212955.

[Files and hashes](cmcontrolfiles.csv) · [All measurements](cmcontrolall.csv) · [Per-crossing contrasts](cmcontrol.csv)

## An unexpected coincidence

For each star I moved the window by whole binary periods within the sector. TIC 198212955 had the deepest dimming among its comparison dates six times in 24 windows. TIC 199712572 did so six times in 28. Both averages are still small compared with CM Dra, at 237 and 51 ppm respectively.

I simulated 65,536 sets of comparison dates using one shared shift per sector for both crossings and all available targets. This retains correlations between stars. I allowed only shifts with adequate simultaneous coverage. About 2.66% of these trials had at least one comparison star with six or more deepest dips. Only 20 of 65,537 sets including the real dates had two such stars. Across the 16 stars together, 23 deepest dips were seen, a total reached in about 7.4% of sets. The comparison with the second highest count was chosen **after seeing the coincidences**. These frequencies do not account for that choice, the original target and ephemeris selection, changing sector noise, or other tests in this project.

[All cycle shifts](cmneighbors.csv) · [Ranks](cmneighborsrank.csv) · [Simultaneous aggregation](cmneighborsummary.csv) · [Extreme counts](cmextreme.csv)

## Could other stars predict the target changes?

I regressed local drops at CM Dra on simultaneous drops in the other stars with robust ridge regression on a ten-minute grid. Fits excluded one day on either side of each visit. The estimated shared component in the aperture data had a median of 11 ppm. After correction the median dip was 1,389 ppm. All 28 remained positive, including 1,120 and 1,031 ppm in sector 56. This version clips the local line using successive differences, so its uncorrected depths differ slightly.

On other days of the same sectors, two-day test blocks with a gap to training gave a median robust scatter of 552 ppm before and 556 ppm after correction. The regression has little predictive value. It cannot exclude a nonlinear detector effect, local background, selection of noisy dates or variations particular to the target.

[Regressions](cmcommon.csv) · [Coefficients](cmcommonslopes.csv)

## Reproduce

Using only the tables in this folder, run the following.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmcontrol.py --summary
    python cmcontrolplot.py
    python cmneighbors.py --review
    python cmextreme.py
    python cmcommon.py --review

To repeat the measurements from [original TESS observations](https://archive.stsci.edu/tess/) run these commands after compiling the library. The first script caches the individual light curves for the others.

    python cmcontrol.py
    python cmneighbors.py
    python cmextreme.py
    python cmcommon.py
    python cmcontrolplot.py

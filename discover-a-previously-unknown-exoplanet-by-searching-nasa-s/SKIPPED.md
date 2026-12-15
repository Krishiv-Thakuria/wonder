# A 45-day false alarm in KIC 4245897

The [moving-star survey](MOVING.md) gave this field a dip score of **21.79** on 19 training windows. The candidate period is 45.0312876 days. That is precisely four times the stellar period, 11.2578219 days. KIC 4245897 is the extensively studied semi-detached binary [V583 Lyr](https://doi.org/10.1088/1538-3873/abacd4).

I repeated the measurement on the three skipped binary orbits in each group of four, using only the training quarters.

| Orbit in each group | Usable windows | Positive in both flux series |
|---|---:|---:|
| Selected | 19 | 19 |
| First skipped | 19 | 19 |
| Second skipped | 17 | 17 |
| Third skipped | 20 | 20 |

[Every single window](cb424.csv) reaches the clip of five in both light curves. The score follows directly from five times the square root of 19. **There is no separate 45-day signal in this test.**

Inverting the motion correction puts the supposed transit center 2.22 hours after secondary eclipse. The eclipse mask removes 9.80 hours on each side. The nearest samples in the projected transit window lie at least 7.59 hours from the center in actual telescope time. Near this binary phase the coordinate transformation compresses elapsed time, so a few samples from the edges of the mask suffice to populate a window with no measured center.

I will retain this in the original forecast table and in all survey comparisons. The skipped-orbit and coverage checks reject it as a candidate. Test quarters have not entered this calculation.

Recheck the [grid selection](cb424grid.csv) and counts offline with `python cbskip.py`. To repeat from the archive, compile cbfold.cpp as in MOVING.md and run the following commands from a clean checkout.

    python -c 'from beatfetch import run; run("train",only="4245897",fields="cbstars.csv",prefix="cbfiles_")' --cloud
    python -c 'from cbscan import *; v=next(r for r in read("cbstars.csv") if r["kic"]=="4245897"); Path("cbscans").mkdir(exist_ok=True); write("cbscans/4245897.csv",scan(v))'
    python cbskip.py --measure

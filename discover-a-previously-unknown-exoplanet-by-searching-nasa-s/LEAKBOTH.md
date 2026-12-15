# One known false positive can survive a change of spacecraft

**Reject the 8.46646-day dip on EPIC 211808055, also known as TIC 21223810.** K2 selected this trial at rank seven in the supplemental search. At those times TESS has five usable events. The lower score across raw and corrected flux is 4.19. Just 13 of 8,192 phase shifts of that particular trial score as high. This comparison omits the thousands of other forecasts.

[Kostov et al. (2019), Figure 2](https://www.astroexplorer.org/details/ajab0110f2) independently identify this system as a false positive caused by a bright field star. Our [K2 timing check before the TESS test](K2LOCK.md) flagged this field because a 3.383-day mask misses eclipses consistent with a reported 3.38199819-day alternative. An 87-second mismatch accumulates over many orbits.

When these predictions reached TESS we found the following.

* The two high-scoring windows both occur in sector 44. Their midpoints fall 36.04 minutes before and 3.57 minutes after the alternate eclipse times. Both reach the score cap of 4.5 on both products. The remaining three windows have corrected scores of −0.91, 1.04 and 0.24.
* In TESS sectors 44, 45, 46 and 72 the raw aperture brightness near the alternate eclipse times is 14.8, 17.5, 18.2 and 11.9 percent below the local baseline. This compares the median within 0.03 day of eclipse center with the median 0.18–0.28 day away. These approximate eclipse contrasts do not measure the depth of a new object.
* Add the alternative timing to the default mask, remove the affected exposures, remeasure the local baseline and scatter, and score the same trial at exactly the same time. The two extreme windows disappear. The score drops from 4.19 to −0.05 with three usable windows left.
* Across all 32 unaltered forecasts on this field the largest dip score after the second mask is 0.28. The highest apparent brightening falls from 6.98 to 1.62. A nearby eclipse in the sidebands can change a measured depth even when it misses the central window.

This is a diagnostic after seeing the independent data. The registered full survey still uses every original forecast and mask, including these false positives, with both signs competing together.

[Predictions before and after masking](leakboth.csv) · [Times relative to alternate eclipses](leakbothwindows.csv) · [Contrasts by sector](leakdepth.csv)

    python leakboth.py --offline
    python leakboth.py

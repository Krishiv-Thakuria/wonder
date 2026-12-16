# Looking directly at the light from CM Draconis

Do the dips require a model of the binary's changing brightness? I returned to the aperture measurements without the phase correction, smoothing or flare mask from the [first comparison](CMTEST.md). I used the same orbit grid point. The shaded interval covers the **full** projected stellar radius. The earlier calculation used a narrower window and more restrictive quality cuts.

![Every observed pair in the later data](cmdipchart.png)

In the seven later comparison sectors with coverage, 13 of 14 windows show dimming in both products. The median raw aperture drop is **1,239 parts per million**. The sector 76 window that brightens has a large positive spike. It was excluded by the first analysis. A few hours of held-out data can contain a flare as well as a possible crossing. This is a check of the method on the same photons. The earlier 13/13 result and this 13/14 result should never be added together.

For every projected crossing I removed the central binary eclipses, then fitted a separate line to the light on either side, excluding both projected disks plus a margin. Outlier rejection applies to those reference points only. I retained the data inside, even large upward excursions. The [table](cmwindow.csv) gives actual left and right counts. A small or zero count on one side means the estimated depth depends heavily on the trend. The tabulated errors assume independent residuals of comparable scatter. Activity, eclipse wings and imperfect transit predictions can make them much too small. The [individual residuals](cmresid.csv) include the comparison points used to fit the slopes. Times are BJD on the TDB scale minus 2,457,000. Depth is positive for dimming. Plotted flux is negative for dimming.

## Other dates

* S86 has drops near both predicted crossings. The raw depth is 833 ppm for the first crossing and 1,010 ppm for the second. Only the first has reference samples on both sides. This sector was omitted from the earlier experiment because I had already inspected a different aperture on the same sky in fast observations.
* In the older S15 full-frame measurements there are only **two half-hour exposures** centered inside each predicted transit. The local fit gives 488 and 203 ppm with just four sideband samples per fit. No strong conclusion follows.
* In training, S26 has two apparent brightenings at predicted windows, and some other long crossings run into stellar eclipses. A physical model should explain missed and unusual events as well as successes. The two stars exchange their order on the sky. First and second in this figure are in time order for each visit.

## Reproduce

    python cmdra.py search
    python cmdra.py test
    python cmextra.py 15 86
    python cmwindow.py
    python cmdipchart.py

The last command uses the shared residual table alone. The new inputs are the MIT QLP sector 15 light curve for TIC 199574208 (SHA-256 7db958b3364f3adbb8435250a2a781d947a06bd716f22f0c18f3cc40ed59a365) and the sector 86 SPOC two-minute light curve (54478f09741e2b846b4769cb495c2ea68dd716bb71c4a8ec0e2a2b4a37ec8b81). Both are NASA TESS products via MAST. Sector 56 remains reserved.

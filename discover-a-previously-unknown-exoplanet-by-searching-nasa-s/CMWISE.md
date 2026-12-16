# An infrared comparison for CM Draconis

I checked observation times in the [NEOWISE single-exposure archive](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) before retrieving magnitudes. With proper motion applied, 830 detections are within 1.5 arcseconds of the expected position. There are 193 two-band measurements passing the [quality and profile cuts](cmwise.py), including 48 without saturation in either band. After excluding times within 0.065 days of a stellar eclipse, 136 remain.

The previously selected **plane_sap6** path predicts five measurements with losses above 500 ppm. Two of these are only 11 seconds apart. The original less restricted fit only predicts dimming in the last two, around BTJD 3128.93 and 3129.06. The same observation can be a different distance from a crossing in different trajectories. Infrared and TESS transit shapes may also differ. Median quoted errors of 17 and 13 millimagnitudes exceed the expected loss of about 1.3 millimagnitudes.

[Query and checksum](cmwisesource.csv) · [Selected times, quality flags and 17 predictions](cmwisetimes.csv)

## Comparison before seeing the brightness

Use [the fixed comparison](cmwisecheck.py). Within each of the two relevant observing visits, compare mean magnitude at the predicted times to the median of other usable samples. W2 is primary because none of the five samples has flagged W2 saturation. W1 is a sensitivity check. Report the number of equal-size subsets giving at least that much apparent dimming. Correlations, stellar variability and the small sample prevent treating this as a detection test. I use the documented 1.57 and 0.57 second timing corrections and a geocentric barycentric light-time approximation.

After the [future prediction setup](CMNEXT.md) run the following.

    python cmwise.py
    python cmwisecheck.py

This work uses NEOWISE data from the NASA/IPAC Infrared Science Archive. NEOWISE was a project of the Jet Propulsion Laboratory and California Institute of Technology, funded by NASA.

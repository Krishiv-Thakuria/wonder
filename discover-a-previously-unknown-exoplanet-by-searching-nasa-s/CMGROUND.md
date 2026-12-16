# Can a separate telescope distinguish the CM Draconis paths?

The [Zwicky Transient Facility](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) provides **four possible overlapping exposures on one night**. The observations are too noisy to tell whether a small transit happened. In the original fit the expected change averages 1.75 millimagnitudes. The reported errors would give 5.77 millimagnitudes on the average even with independent errors.

## How much did the brightness change?

The four exposures span 58 minutes near BTJD 1368.72 in 2018, entirely before the selected TESS visits. There are no additional good same-night samples of this source to measure the baseline. The original orbit and two of the four joint fits predict overlap. The other two joint fits predict none. Optical colors differ between instruments, so a prediction based on the TESS depths is approximate.

| Other measurements of this ZTF object | Count | Apparent dimming in millimagnitudes |
|---|---:|---:|
| All outside stellar eclipses | 340 | +6.28 |
| Within 45 days | 102 | +6.10 |
| Within 0.05 days of the same stellar phase | 32 | +8.19 |
| Both restrictions | 10 | −0.72 |

I compared the mean for the four exposures with the median in each reference set. The sign changes, and the robust scatter in the references is 17–26 millimagnitudes. These data cannot establish the source of the TESS dips.

[Comparison data](cmzg.csv) · [Summaries](cmzcheck.csv) · [Coverage and model estimates](cmground.csv) · [Query URLs and checksums](cmgroundfiles.csv)

## Coverage checks

* I advanced the Gaia position of CM Dra with its proper motion, required a match within 1.5 arcseconds and zero catalog flags, and retained 411 ZTF g, three i and zero r measurements. The time conversion approximates each midpoint by adding half an exposure to the UTC observation time and uses a barycentric correction at Palomar. I used the stellar and object model for both signs of time displacement from the initial state. Halving the integration step from 0.05 days changes the four expected losses by less than 0.2 ppm.
* None of 69 [Gaia visits](CMOTHER.md) to this source overlaps a dip above 1 ppm from any of these five paths. I used the published G-band observation timestamps.
* I checked the three northern indexes linked from [MEarth release 11](https://lweb.cfa.harvard.edu/MEarth/DataDR11.html) for coordinates near the J2000 position. None of the parsed coordinates was within two arcminutes. This concerns the target listings only. It does not exclude images of nearby fields.

## Reproduce

    python cmgroundcheck.py

To rerun the archive queries with the published stellar coordinates and Gaia times, use the following. Survey catalogs may be updated.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmground.py
    python cmzcheck.py

Data from ZTF via NASA/IPAC IRSA, Gaia and the MEarth Project. Predictions are based on NASA TESS observations.

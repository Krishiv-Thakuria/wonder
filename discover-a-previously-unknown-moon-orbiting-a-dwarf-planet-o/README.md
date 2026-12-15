# Hubble satellite search

Run from this directory with Python 3, curl, NumPy and SciPy. Tested with Python 3.14, NumPy 2.5.5 and SciPy 1.18.1 on Apple silicon.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy scipy
python inventory.py
python fetch.py 2015RR245
python frames.py 2015RR245
python recovery.py
```

The inventory queries the MAST CAOM service by exact target name. Counts include repeat observations, derived products and failed pointings. The fetcher restricts that list to likely exposure roots with positive integration times and compatible filters. It requests byte ranges from public STScI HST files on Amazon S3, caching the header and a strip of the first calibrated science plane. The files are big-endian float32. If an exposure fails, repeat the fetch command. No data are tracked here.

## 2015 RR245

HST program 16167 has two visits separated by 14.23 days, each with three F606W and three F814W frames. Use this as a sensitivity test given earlier reports of possible binarity. The analysis covers resolved sources only.

The code fits a Moffat profile near the header prediction and translates each frame to the fitted center. A difference of Gaussians suppresses smooth light, followed by annular median subtraction and robust radial scaling. The score caps positive outliers at two units above the lower median across exposures before summing and dividing by the square root of the frame count. These are empirical scores, without a Gaussian significance interpretation. In the 7–35 pixel annulus require a local maximum scoring at least 6 overall and at least 3 in each filter. This does not establish orbital motion.

Recovery rows give radius in pixels, magnitude difference, successes and trials. Each trial adds a shifted scaled copy of the measured primary out to five pixels, at one of 32 rounded azimuthal positions. Success requires recovery within 1.5 pixels. These grid tests omit extra shot noise, subpixel phase changes, color differences and orbital smearing. They measure conditional recovery, not a population exclusion. No data-quality plane is used, so residual cosmic rays, hot pixels and diffraction structure require follow-up.

## Makemake positive control

Run `python fetch.py MAKEMAKE/13668 && python makemake.py` after inventory. Use the two groups of six 725 s exposures. Subtract the opposite visit's median in detector coordinates, blank the saturated inner 12 pixels before filtering, and rank the residual median between radii 13 and 55 pixels. Columns are empirical score, detector offset, approximate separation from the header CD matrix and individual residual pixels in electrons. The primary is saturated, so centering and the separation are approximate. Differencing can erase stationary sources. See [Parker et al.](https://arxiv.org/abs/1604.07461) for the previously reported satellite at 0.57 arcsec in the first visit. This check uses the separation and visit, without an absolute position angle constraint.

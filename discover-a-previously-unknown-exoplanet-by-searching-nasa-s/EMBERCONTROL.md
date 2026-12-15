# Recovering a known planet in twenty-second observations

**WD 1856+534 b ranked first without a period supplied to the search.** The target itself is a deliberate positive control. This [known transiting planet](https://exoplanetarchive.ipac.caltech.edu/overview/WD%201856%2B534) was reported by [Vanderburg et al.](https://arxiv.org/abs/2009.07282). The exercise tests a way to find very short transits and illustrates the need to allow for period uncertainty.

![Transit profiles of WD 1856+534 b in three sectors](emberplot.png)

| Observation | Period, days | Usable dips | Positive | Search statistic |
|---|---:|---:|---:|---:|
| TESS sector 79, blind search | 1.40791915 | 13 | 13 | 12.95 |
| Sector 40, test on earlier dates | 1.40793991 | 19 | 19 | 15.91 |
| Sector 41, test on earlier dates | 1.40793929 | 17 | 17 | 17.25 |

### A small period error matters

The initial period is about 1.84 seconds short of the archive value of 1.4079405 days. After roughly 750 orbits the accumulated timing error exceeds twenty minutes. At the exact initial period the scores in the earlier observations are −0.62 and −0.61. A search within ±7.47 seconds per orbit gives best corrections of +1.79 and +1.74 seconds, independently. All [36 earlier windows](emberevents.csv) show dimming in both raw and corrected flux. The earlier dates were used to select each correction, so these are bounded searches. The statistics have no interpretation as false-alarm probabilities.

### Procedure

The code downloads fast light curves from the [public TESS archive](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html). The search file is `tess2024142205832-s0079-0000000267574918-0274-a_fast-lc.fits`, SHA-256 `bd48b56f65985249d12649cbb1b31043b91e6219866eb8b4ba7b2c42d47c139c`. Earlier filenames and hashes are in the [comparison table](embercheck.csv).

1. Keep finite two-channel samples with no quality flags and place them on a twenty-second grid. At each time compare a central interval with two equally long side intervals whose centers are about 1.3 widths away. Require 71% coverage in each interval. Normalize by robust scatter, cap each score at ±8 and average the two channels.
2. Search for dips and brightenings with the existing fast folding code. Test widths of 4, 7, 12, 20, 34 and 55 samples. The nominal range is 0.165 to 8 days, narrowed at each width by the grid size, minimum spacing and baseline. Refine the best ten periods per sign and width on the twenty-second grid. Rank by the lower of the sum divided by the square root of the event count, and the corresponding value after removing the strongest event plus 1.4. Require at least three usable windows. The four-minute winning width emphasizes the deepest part of the transit. It does not measure the full contact duration.
3. Transfer each of the [sixteen leading predictions](embercontrol.csv) to each earlier sector at fixed epoch and width. Allow a period perturbation that accumulates at most 0.60 widths of phase drift over the discovery baseline. Adjacent trials differ by at most 0.16 widths over the full extrapolation. This uses 301 periods in sector 40 and 293 in sector 41 for the top dip.
4. For the [display](emberbins.csv) average aperture light in forty-second bins after local line fits outside ±15 minutes. This uses separate coverage requirements. The pipeline estimates that only about 2.6% of the aperture light comes from the white dwarf in sector 79 and about 3.5% in the earlier sectors. Dilution is severe and uncertain. The displayed flux loss is relative to the whole aperture.

**Caution for inverse controls.** The strongest apparent brightening is also close to the true period. Its sector 79 center is about nine minutes before the deepest dip. An eclipse falling in a side interval can make the center appear bright. A positive and negative pair requires inspection of the whole local shape.

### Reproduce

Run from the challenge directory with the packages listed in the README. Downloads total about 35 MB. No input ephemeris is used by the blind search.

```sh
c++ -O3 -std=c++17 phase109.cpp -o phase109
python emberscan.py
python emberbridge.py
python emberplot.py
```

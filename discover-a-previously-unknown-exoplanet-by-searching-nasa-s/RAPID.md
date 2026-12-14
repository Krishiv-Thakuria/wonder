# TIC 381614400 • cataloged eclipsing binary explains the dip

**Rejected as a planet lead.** [Gaia DR3 eclipsing binary 5864390161763043200](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/358/veb&Source=5864390161763043200) lies 5.07 arcseconds west and 13.86 north of the target, close to the displacement inferred below. Its catalog period is 1.4771488654 days. Half is 0.738574433 days, within 0.13 seconds of the revised trial. The two catalog eclipse centers fall about 25 and 30 minutes from the nearest predicted centers at the reference epoch. This is within the observed dip width.

The catalog's two-Gaussian model uses a fixed period, epoch and shape. Fitting only its contribution to the aperture and a constant level gives positive amplitudes in all seven sectors. In the four recent sectors the fitted contribution is 320–389 ppm of total flux, consistent in scale with a faint contaminant. No matching binary appears in the same 150-arcsecond catalog search around HIP 82633 or TOI-4298. Gaia catalog incompleteness leaves other blends possible.

![Archival and recent profiles](rapid.png)

TESS sectors 99–102 gave a 0.73861522-day signal. The minimum in sector 11 arrived about 0.19 cycles late. I publicly recorded a revised period of 0.7385730 days at BTJD 4046.24 before checking the other two archived QLP sectors. At that revised period and a 0.12-day box, sectors 38 and 65 give 77 ± 25 and 81 ± 23 ppm. The original timing gives −32 ± 23 and 37 ± 24 ppm.

The position changes too. A simultaneous linear baseline, pointing and tapered dip fit gives 103 ± 13 ppm in raw aperture light across 117 recent windows. The photocenter moves south when the system dims, giving a northward deficit of 1.54 ± 0.21 milliarcseconds. All four detector orientations have the same northward sign, including 1.73, 1.63 and 1.70 milliarcseconds in sectors 100–102. Quadratic pointing terms give 1.48 ± 0.21. The quarter-phase controls have much smaller shifts. A simple flux-weighted estimate suggests a source roughly 15 arcseconds north of the aperture photocenter. Finite aperture and crowding affect that estimate. A background variable is a serious concern. I do not count this as a planet candidate on the bright star.

```sh
python archiveqlp.py fastsky.txt
python rapid.py --download
python motion.py
python gaia_eb.py
```

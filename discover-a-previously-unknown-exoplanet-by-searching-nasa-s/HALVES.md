# Two strong signals repeat halfway through their proposed orbits

**Both are poor planet leads.** A white dwarf in the [twenty-second survey](EMBER.md) and a red dwarf in the [small-star survey](SMALLSTARS.md) both show clear dimming near predicted times. But so does the light halfway to the next proposed transit. The entire smooth variation repeats. The dips occupy the bottoms of much broader waves.

![Alternating halves of two brightness patterns](halves.png)

### Compare neighboring dips in the same observations

For each complete pair I measured the apparent loss at the predicted center and again half a proposed period later. A local line and a fixed trapezoid measure the curvature in each window. These apparent depths need not represent an occultation. Quoted uncertainties group four consecutive available pairs within each sector.

| Star | Pairs | Selected phase, ppm | Halfway phase, ppm | Difference, ppm |
|---|---:|---:|---:|---:|
| TIC 321979116 | 67 | 2,413 | 2,263 | 151 ± 307 |
| TIC 156002545 | 80 | 16,309 | 16,183 | 126 ± 147 |

The raw flux differences are 203 ± 312 and 172 ± 140 ppm. Neither measurement shows convincing extra dimming specific to the proposed transits. The figure uses the median light in phase bins, while the table uses local fits to [matched event pairs](halves_events.csv) with enough samples on both sides. This accounts for the different vertical scales.

### A known rotating white dwarf

TIC 321979116, also WD 2359−434, was the first bright white dwarf to pass the newest-sector screening cuts. The search scored a 5.387-hour dip at 8.34. Excluding samples within 1.1 trial durations of those dips, a local sinusoidal fit near twice the trial frequency gives **2.695 hours**. The [published rotation period](https://academic.oup.com/mnras/article/528/4/6056/7595799) is 2.694 ± 0.002 hours. A rotating star explains this signal well. The literature supplied the existing identification and period. The reserved photometry remains unopened.

### A red star with pronounced variation

In the recent search at 0.705912 days, all 87 standardized window scores on TIC 156002545 favored dimming. Of these, 86 had positive fitted depths before centering the scores. The detection score reached 15.16. The [masked periodic fit](halves_sectors.csv) gives 8.469 hours separately in sectors 103, 104 and 105, with normalized power near 0.90. The wave extends well outside the proposed events. We have not determined the underlying stellar mechanism.

These are post-selection checks. The two stars still follow the original repeat tests, even though stellar variations could also pass those tests. This comparison cannot rule out a smaller planet on a different orbit.

### Reproduce

The [inputs](halves_input.csv) name the latest fast file and the three recent standard files along with the two search clocks. The code downloads those files only. It uses no earlier photometry. From the challenge directory run `python halves.py` to reproduce the [paired measurements](halves.csv), frequencies and plot.

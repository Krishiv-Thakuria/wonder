# Short orbits in 317 additional Kepler systems

I selected 317 Kepler fields with multiple catalog objects for a new search. The aim is to find a short orbit interior to or among the known ones. Earlier experiments showed that imperfect masking of changing transit times can cause spurious signals even on separate dates. Here I avoid systems with large timing flags and reserve every third available quarter starting with the second. The first training downloads have begun.

### Which stars

Use the [Lissauer et al. catalog](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt), excluding the 127 fields in [the previous study](SUNRISE.md) and the four [pixel remeasurements](KEST.md). Require at least two entries per field. Each must have first two status letters PP, positive duration, period above 1.3 days, depth between zero and 12,000 ppm, no transit timing model requested by the first flag and no 8 or 9 in the last timing flag. These criteria cannot exclude all timing variations.

Use the innermost listed object for the stellar parameters. Require a period below 30 days, a stellar radius above 0.15 and at most 1.3 solar radii, a density above 0.35 g/cm³ and Kepler magnitude between eight and sixteen. Sort by estimated Earth transit depth times the square root of brightness, processing up to 64 fields per group. Require nine available quarters to search a field. Keep all 317 in the statistical correction even if files are missing.

[Targets](dawnplan.csv) · [747 catalog objects and masks](dawnmasks.csv)

### Timing controls

Use the [harmonic search](SUNRISE.md) between 0.22 and 2.4 days, then fit five local frequency offsets, three chord durations and a range of phases on the training dates only. On the same eleven known planets as before, with the new quarter split, the largest timing error across comparison-quarter midpoints improved on nine stars. The median of those largest errors fell from 11.64 to 8.87 minutes. The median time-domain score on the separate dates increased from 11.49 to 12.92. Two timing errors and three scores worsened.

In the control only, keep the top four periods per sign without filtering integer multiples. With each known signal left unmasked, 27 of 88 predictions passed. All eleven known planets passed at rank one. The other sixteen included three brightenings. All 27 periods were within 0.005% of a simple multiple or fraction of the known orbital period, including a two-thirds period. A brightening can occur when a real transit falls in a reference window.

When I masked the known events again, twelve predictions had insufficient coverage, shown as −1000000 in the table. The highest remaining score among the other fifteen was only 1.87. This demonstrates why a period match alone cannot establish a separate object.

[Timing changes](dawncontrols.csv) · [Separate-quarter tests](dawncontroltest.csv) · [Rechecking all passing periods after masking](dawnremove.csv)

### Rule for the new data

Mask every catalog entry, keep up to four distinct periods per sign and skip near integer multiples of known or already selected periods through twelve. Fit the search data only. Save and publish the predictions for each group before accessing its reserved quarters. For the time-domain score compare a folded exposure-integrated box with flanking windows, using the weaker of the two flux reductions, limited by the weakest score after omitting one quarter plus 1.6.

Require an initial harmonic score of at least 5.5 and time-domain scores of at least four on each split. At least two comparison quarters must have coverage, with positive contrast in both flux series on at least 75% of usable quarters. Randomly rotate each comparison quarter in phase 131,072 times, applying the same phase fraction across the predictions in that quarter. Compare with the maximum at either sign on that star. Multiply the resulting tail probability by 317 and require a value at most 0.05. A passing signal still needs event, contamination, noise and prior-report checks.

### Reproduce

Use the [main dependencies](README.md). The first block uses the 159 files for controls, separate from the new target sample.

    python sunrise.py --fetch
    python dawnfit.py control
    python dawnhold.py control
    python dawnremove.py

The second block uses the new sample. Group numbers range from 1 to 5. The catalog snapshot is included. Regenerate it with `python dawnload.py plan --fetch` if desired. Transfer failures are resumable by repeating the same command. The last two lines belong after publication of the group's predictions.

    python dawnload.py 1 train
    python dawnfit.py 1
    python dawnload.py 1 check
    python dawnhold.py 1

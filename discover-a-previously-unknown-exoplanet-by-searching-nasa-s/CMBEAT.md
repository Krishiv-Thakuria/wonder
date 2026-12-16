# Can the dips tell us where the stars are?

Across seven 2024 visits, the dips favor stellar positions near the ones predicted from the stars' eclipses. Shifting the stars by nearly half an orbit works almost as well in some comparisons. The two red dwarfs are similar enough that exchanging them can leave the pair of transits almost unchanged.

![Sliding the position and relative phase of the two red dwarfs against a fixed planet path](cmbeat.png)

**How to read this.** The dotted line in the upper panel places both stars at their predicted positions throughout the observations. At the edges of the plot the stars have approximately traded places. In the lower panel either star can start anywhere, and the displacement increases by a fixed fraction of a stellar orbit each time the proposed planet returns. The dotted line means no drift. Both plots use the same TESS observations. The two colors show the effect of removing a local estimate of the stars' recurring brightness changes.

## What the numbers say

I fixed the [forward path](cmrace_sap6.csv) from [eight earlier visits](CMRACE.md) and measured the reduction in robust loss relative to a separate line in each continuous block. Higher is better. Scores are specific to a given set of measurements. A negative score means that adding the transit prediction made the fit worse.

| Seven later visits | At eclipse timing | Best of 1,024 common offsets | Offset of best fit | Best with drift |
|---|---:|---:|---:|---:|
| Adjacent cycles removed | 290.8 | 293.9 | −3.6 min | 309.9 |
| Raw aperture flux | 242.0 | 249.2 | +891.8 min | 265.7 |

The eclipse prediction ranked **4th and 11th** respectively. Half a stellar orbit is 913.2 minutes. Allowing a drift, both reductions favor a shift of less than four minutes at the central visit and an additional 2.2 or 3.1 minutes each time the planet returns. These are fitted offsets, with no implied error bars. Offsets separated by an integer number of orbits per return are indistinguishable by construction.

Across all 17 visits, the unshifted prediction ranks second with the cycle correction and first without it. The raw data favor alternating the stars on successive visits when drift is free, and both versions favor this near-swap in the eight training visits. Sector 26 again gives a worse fit at the predicted positions in both versions. Sector 86 gives a worse fit in raw light. Individual visits can prefer substantially different offsets.

## Limitations and reproduction

This is a retrospective consistency check. The original search used the actual stellar ephemeris, the orbit was fitted under its gravity, and the eclipse masks and cycle correction use the real phases. I slide the stellar disks in the light calculation only. The displaced models are artificial comparisons. Coverage of the simulated transits changes with displacement. The ranks do not measure the chance of a false detection.

Use the [earlier fit](CMRACE.md), two-minute files and compiled integrator. Run [cmrotate.py](cmrotate.py) and then [cmbeat.py](cmbeat.py). Each visit spans ±12 hours about the initial 27.9332-day prediction. Eclipses within 0.065 days of either center are excluded. Gaps over 0.02 days start a new block. Blocks with fewer than 36 samples are dropped. I integrate three samples per exposure and interpolate a tabulated limb-darkening model. A second grid interpolates the resulting scores as a function of offset over visits and profiles out the common starting position.

[Individual visits and ranks](cmrotate.csv) · [Full phase curves](cmrotategrid.csv) · [Drift fits](cmbeat.csv)


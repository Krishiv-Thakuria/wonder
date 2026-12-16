# Fewer free parameters help the CM Draconis predictions across long gaps

Three simpler trajectories agree on the sign of the seasonal comparisons. Each one improves the fit in each of three omitted groups, in all four reductions of the same data. The [more flexible solution](CMLEAVE.md) performed worse than a local brightness trend alone when the first or last group was excluded. **Every version still misses sector 26 when it is the only visit excluded.**

![Fits to observations excluded one group at a time](cmquiet.png)

## What changed

All trajectories integrate the acceleration of a massless object due to both moving stars. I restricted the starting state. Each model can change the starting phase, the orbital period and the object’s radius.

* **Same plane** sets the object in the binary plane and starts with the adjusted near-circular velocity in the [dynamics code](cmdynamics.py).
* **Free tilt** adds two inclination coordinates while keeping the same prescription for the initial speed.
* **Free distance** stays in the plane but frees the first shape coordinate, changing the initial orbital distance and transverse velocity together.

All three fix the initial radial velocity term at zero. These constraints apply at the reference epoch. The trajectory can still develop noncircular motion. I tried two starting periods and selected between them using only the retained windows. Each missing group requires a separate fit.

| Excluded observations | Gain range across 12 comparisons |
|---|---:|
| Sectors 16, 24, 25, 26 | +22 to +63 |
| Sectors 52, 56, 57, 58, 59 | +160 to +227 |
| Sectors 76, 78, 79, 82–86 | +250 to +300 |
| Sector 26 alone | −45 to −35 |
| Sector 56 alone | +9 to +39 |

The gain is summed over the omitted windows. A whole season can improve when some individual visits disagree. In single-visit omissions, between 13 and 15 of the 17 visits improve, depending on model and reduction. With all visits included, the simpler models give radii between 1.34 and 1.50 Earth radii conditional on a transit interpretation.

These tests were designed after inspection. The period family, windows and choice to investigate a simpler model all draw on the same observations. Scores compare predictions against local trends. The spread over models does not measure uncertainty, and no independent telescope has confirmed the signal.

## Reproduce

    python cmquietplot.py

The [table checker](cmleavecheck.py) also works without plotting. Four suffixes denote raw aperture or corrected measurements, with a phase template using six cycles on either side or with only a local line. The cmquiet tables contain starting states and total gains. The cmquietparts tables break them down by visit and window.

    python cmleavecheck.py plane tilt radial

For a full fit, follow the [photometry and compilation steps](CMJOINT.md) and then run the following.

    for k in sap pdc; do for w in 6 0; do python cmquiet.py "$k" "$w"; done; done

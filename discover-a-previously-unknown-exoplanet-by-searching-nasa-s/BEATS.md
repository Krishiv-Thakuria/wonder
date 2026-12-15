# Can a planet's changing transit times tell us where to look for a companion?

I selected 44 Kepler stars with one surviving transiting object in the cumulative KOI table, and 32 comparison stars with a second object whose period falls in a predicted band. The 527 period intervals on the single-object stars have a median width of 40 minutes. The intervals describe possible orbits. There is no new transit detection in this step.

## From timing to period

[Holczer et al. (2016), tables 3 and 5](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J%2FApJS%2F225%2F9) give individual transit times and the long cycles in their early and late arrivals. Use the primary cosine fit with at least 13 timings, a measured cycle S with uncertainty at most S/4, and an [archive](https://exoplanetarchive.ipac.caltech.edu/) period under 60 days. Ignore objects labeled false positives when counting planets. Retain them for masking. Some systems have other known nontransiting companions.

For each j in 2, 3, 4, take each possible ordering of inner and outer planets and both signs in

    j / P_outer - (j-1) / P_inner = ±1 / S

This is the near-resonant superperiod approximation in [Lithwick, Xie & Wu](https://arxiv.org/abs/1207.4192). Propagate three times the relative uncertainty of S (with a 1% floor before multiplying) linearly through frequency. Keep full intervals inside 0.4 to 140 days. An interval can be wrong because of resonance dynamics, a different orbital configuration, a stellar companion or spurious timing shifts. The nominal widths are search choices.

* [Stars and controls](beatstars.csv) use the [initial intervals](beatbands.csv) from the archive periods. Among multiple matches keep the smallest frequency difference divided by the interval half-width for each star. The 32 controls are selected on period agreement. They test whether a search recovers the right signal within these bands. They cannot measure overall sensitivity to planets.
* [Phases](beatphases.csv) come from 7,614 unflagged, non-overlapping measured transit times. Fit a linear trend and a sinusoid at the published cycle with robust weights. Phase is in radians at BKJD 800, using a sine, positive for a delay. Use the published table 3 expected times to derive a mean orbital period, then recalculate the [final search intervals](beatscan.csv). All 32 comparison periods remain inside.
* Plain [catalog masks](beatmasks.csv) would miss 83 of 119 measured centers on KOI-142.01 and 26 of 59 on KOI-227.01. For the timing anchor replace the epoch and period with the table 3 linear fit and expand the half-width to cover the largest retained deviation plus 60% of the original half-width if necessary. Other catalog objects retain their masks. Leave out just the designated companion for each control.

## Test design before examining the additional dips

Search long-cadence data in quarters 0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15 and 17 where available. Try a periodic transit and two versions shifted opposite to the known timing variation with amplitudes 0.5 and 1.5 transit durations. This is a template family. The phase relation can vary with eccentricity, and a fit does not establish a gravitational interaction.

Keep the strongest dip and brightening per band, then the top three bands per direction on each star. Commit these forecasts before retrieving the remaining light curves. Test them with no refitting on quarters 1, 4, 7, 10, 13 and 16. The anchor timings and KOI catalog use the entire mission, so the split tests flux prediction conditional on existing catalogs. The two flux products share observations.

For a lead require at least three positive windows in both raw and corrected light, two quarters, a weaker score of at least 3.5 and at least 2 after dropping the strongest event per product. Require at most 408 of 8,192 shifted maxima to tie or exceed that score across the 44 stars, using both signs. The primary comparison uses rank one only. Other ranks must beat the maximum across all ranks. The shifts translate each quarter by a random fraction of an orbit, preserving common shifts within a field. Controls are scored separately. Any survivor still needs catalog, pixel, binary, variability and independent checks.

## Reproduce

    python beatlist.py --fetch
    python beattime.py --fetch
    python beatfetch.py train

The first two commands regenerated all five tables identically in a second download. The cumulative query returned SHA-256 3d67fa25f5ba1dfc89803174f9f910a875dcf0fd2f6e5d92d43720773a277c5e. For the original sample use the committed output files directly if the catalogs change. The final command fetches public training quarters from MAST with a delay and can be resumed.

## First control on real light curves

![Recovered transit of Kepler-24 c](beatpilot.png)

The first star in KIC order is Kepler-24. Its known planet b sets the timing cycle. The target c was deliberately left in the flux. The search code does not receive c's period or epoch. The training sample includes 11 available quarters. The best of the twelve intervals recovered a period of 12.333544 days compared with 12.333439 days in the catalog. The difference of about nine seconds describes agreement, not a precision estimate. The strongest alternative near 4.111 days is a third of this period. All 49 usable windows had positive depths in both products. [Both signs and all intervals](beatpilot.csv) and [plot measurements](beatflux.csv) are included.

The plotted flux is PDCSAP with a new local straight-line baseline fit between 3.5 and 9.6 hours on each side. The plot shows individual measurements and 45-minute means with standard errors. It uses the same quarters as the search.

For the actual search, subtract the mean of the central window from a linear interpolation between the two shoulders at 0.7 to 1.7 durations either side. Each of the three windows needs 65% coverage and at least three measurements. Subtract the quarter median of these contrasts and scale by 1.4826 times their median absolute deviation. Clip each at five before summing and dividing by the square root of the event count. Score the weaker product. Search 0.08, 0.14, 0.22, 0.34 and 0.50 days for durations below a quarter of the shortest period in a band. Require five windows in at least three quarters. The timing modulation shifts each nominal center u by

    -mode * duration * sin(2 pi (u - 800) / S + phase)

Centers are rounded to a 0.01-day grid in BKJD. Phase steps are at most a quarter duration and the frequency grid limits cumulative drift between adjacent steps to a quarter duration over 1,500 days. Scores are ranking statistics with correlated noise.

Compile with a C++17 compiler, then run an injection and the first control only.

    c++ -std=c++17 -O3 beatgrid.cpp -o beatgrid
    python testbeat.py
    python beatpilot.py --fetch

The injection has a 7.168-day orbit, 0.14-day transit and 0.21-day timing amplitude. It recovered 7.167997 days with the correct modulation and 56 reserved windows. These are simulated observations. To redraw only the real control from the published measurements run python beatpilot.py --plot.

[Comparison across all 32 controls](BEATCONTROLS.md) includes a separate strictly periodic search, individual timing errors and an added-noise test.

[The high-scoring KOI-1546 field](SLOPE1546.md) shows a previously detected variation with a dip halfway between the predicted dips.

## Additional comparison declared during training

The strong [nonplanetary modulation on KOI-1546](SLOPE1546.md) motivates reporting a separate field-specific check. The original rank-one and all-rank rules above stay unchanged, including this field. As a training-only illustration, shift the top three peaks per sign by the same method planned for the reserved observations. The 95th percentiles of the within-field maxima are 11.18 on KIC 5475431 and 2.13 on KIC 4242147. These are two selected fields and the shifts reuse training observations. This comparison is about differences in background variation. It cannot assign significance to those training peaks.

On the reserved observations, also count how often the maximum of all six predictions of the same star reaches or exceeds the observed weaker score. Take a plus-one fraction out of 8,193. Multiply by 44 for the 44 search stars. Record a supplementary flag when the other coverage, score, positive-window and strongest-event conditions hold and this value is at most 0.05 (at most eight equal or higher maxima). The top 32 shifted maxima per field suffice to audit this decision. This test can flag an unusual result on a quiet star even if another star has very strong correlated variation. It is descriptive and does not override either original rule. No correction is made across different diagnostics or past searches.

The two training examples can be checked after compiling beatgrid and fetching training quarters.

    python beatreplay.py

[Forecasts frozen before the reserved quarters](BEATLOCK.md) include all controls and brightness-slope checks.

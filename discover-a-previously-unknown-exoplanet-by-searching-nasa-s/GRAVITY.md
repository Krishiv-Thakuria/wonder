# Could the two known planets reveal the inner TOI-1438 signal through gravity?

**No useful test at an Earth mass with these data.** An extra body on the [proposed 2.461786-day orbit](TOI1438.md) would perturb the transit times of the known planets. This test looks only at their transits and excludes the proposed dips. A circular, coplanar calculation predicts a timing change far smaller than the available precision.

| Known planet | Measured transits | Sectors | Median single-event error | Timing pattern from one Earth mass | Uncertainty in the fitted pattern |
|---|---:|---:|---:|---:|---:|
| b | 131 | 38 | 384 s | 1.35 s | 33.5 s |
| c | 64 | 35 | 458 s | 0.14 s | 83.5 s |

The pattern is the standard deviation of predicted shifts over **observed** events. The last column multiplies that scale by the uncertainty of the fitted, signed coefficient in the corrected light curve. The raw measurements give uncertainties of 33.7 and 88.3 seconds. The two products share the same exposures.

## Gravitational calculation

Use the [published TOI-1438 solution](https://arxiv.org/html/2508.21533v1) for the stellar mass of 0.876 solar masses and the two inner confirmed planets of 9.4 and 10.6 Earth masses, with mean periods 5.139670 and 9.428089 days. Add a trial mass of zero, one or five Earth masses at the refined period and epoch. Here one Earth mass is an illustrative sensitivity test. No mass is inferred from the depth.

Integrate the planar Newtonian equations in coordinates relative to the star, accounting for the star's acceleration. Initialize circular, edge-on orbits at BJD TDB 2458660. Track near-side crossings with cubic interpolation to day 2461100. For each simulation, iteratively adjust the initial orbital periods and phases to recover the same mean transit periods and epochs. Compare timing departures from these common linear clocks. This matters because a constant timing offset or period difference can be absorbed by the measured ephemeris.

The two known planets perturb one another even at zero trial mass. Over the simulated span the zero-mass timing scatter is 45.7 and 29.1 seconds for b and c. Increasing the trial mass from zero to one Earth mass changes their timings by 1.26 and 0.13 seconds RMS over all cycles. Dividing the five-Earth-mass change by five gives 1.26 and 0.13 seconds again. The maximum change to the one-Earth-mass response when halving the integration step from 0.002 to 0.001 day is below 0.0001 seconds. A check with all three planets massless recovers unperturbed linear transit times within 0.004 seconds at the smaller step.

## Observational test

Take the 38 original TESS two-minute light curves. For each planet, remove exposures within 0.115 day of either other sequence, including the putative inner one. Require coverage on both flanks and near the center. Subtract a line from the outer parts of each window. Fit a common trapezoid integrated over an exposure, with a common epoch and period correction. The corrected durations are 62.4 and 103.5 minutes. For each event project the time derivative of this template away from its local level, slope and depth. This provides a noisy linearized timing measurement without selecting events that appear to have the deepest transits.

Fit a constant, slope, known interaction waveform and trial interaction waveform simultaneously. Use inverse variance weights with errors clustered by TESS sector. The signed coefficient of the one-Earth-mass waveform for b is −45.5 ± 24.9 on corrected flux and −59.9 ± 25.0 on raw flux. The coefficient for c is 132 ± 606 on corrected flux. The b estimates have the wrong sign for a detection. A synthetic timing displacement of 60 times the template added to the existing windows produces a coefficient increment of 58.9 for b and 60.0 for c. This checks sensitivity to a deliberately enlarged timing perturbation.

These coefficients are diagnostics. Extrapolating a first-order waveform to large masses cannot yield reliable mass limits. This calculation neglects eccentricities, mutual inclinations, additional long-period bodies, light travel time and uncertainty in the orbital solution. The timing test uses the same telescope and an inner clock chosen with those data. It does not establish independence or novelty.

[Simulated crossings](pull1438.csv) · [Window measurements](timing1438.csv) · [Fits](sensitivity1438.csv)

Run from the challenge directory with the README dependencies and a C++17 compiler. The first command reproduces the table offline. The numerical check runs at both time steps. The last command retrieves the original TESS files if absent.

    python sensitivity1438.py --offline
    c++ -std=c++17 -O3 pull1438.cpp -o pull1438
    python pull1438.py
    python sensitivity1438.py --local

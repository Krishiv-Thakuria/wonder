# How much would an orbiting object move the stellar eclipses?

A companion can pull the binary closer or farther away, changing the time it takes light to reach us. It can also change the relative positions of the stars. These timing effects test whether a massive object is compatible with the [27.93 day transit hypothesis](CMGUIDE.md). The observed [stellar eclipse times](CMSTELLAR.md) are public and have already been examined. I am recording this analysis choice before projecting them onto these new model waveforms. This is a retrospective diagnostic.

## Simulated signal

I started with the 594 previously measured primary and secondary eclipses. I dropped times within 0.70 days of each nominal conjunction to reduce contamination by a putative transit. I also required 15 remaining eclipses per sector including at least four of each type. This leaves **531 eclipses in 21 sectors**.

For each sector I used the binary orbit and a massless trajectory from the [forecast set](CMNEXT.md) 0.6 days before the first retained eclipse. I multiplied the outer position and velocity by (1 + companion mass / stellar mass) to the one-third power to preserve the approximate orbital period. I integrated the three mutual forces over that sector and found minima in sky-projected star separation. I subtracted the times in a matching zero-mass simulation and added the propagation delay from the binary's center of mass. Coordinates toward the observer have positive line-of-sight distance, so a companion on the near side moves the stars away and contributes a positive delay. This resets every sector. It does not require a single accurate model for years of accumulated drift.

My reference is the plane_sap6 trajectory. After removing a separate offset for each eclipse type and a common linear slope per sector, the predicted timing RMS at one Jupiter mass is 0.112 seconds. At 13 Jupiter masses it is 1.420 seconds. The sensitivity to the starting point is 0.008 seconds RMS at 13 Jupiter masses when starting four days earlier. Halving the step size changes the projected 13 Jupiter mass prediction by at most 0.000006 seconds. A second solver using inertial coordinates, DOP853 and bracketed eclipse times on sectors 16, 57 and 86 agrees to 0.00006 seconds even before detrending, at 1, 13 and 30 Jupiter masses.

[Mass grid and numerical checks](cmthreescales.csv) · [Per-eclipse reference templates in seconds](cmthreetimes.csv)

## Test plan

Use raw aperture timings first. Remove the same offsets and slope as in the simulations. Estimate a signed amplitude by projecting this residual onto the one Jupiter mass waveform, with equal weight per eclipse. Compare the data directly with simulations at 0, 1, 3, 6, 13 and 30 Jupiter masses. For each assumed mass sum the dot products of the residual with the one Jupiter mass waveform, keeping each sector together. Compare to random independent sign changes of entire sectors. For zero use the upper tail for excess amplitude. For positive masses use the lower tail for insufficient amplitude. This assumes independent and sign-symmetric sector errors after nuisance fitting. Flares, spots and shared systematics can violate that assumption.

Repeat with different timing reductions, lower and higher order trends, primary and secondary eclipses separately, omission of individual sectors and the other 16 trajectories. Treat these as checks on robustness. A signed amplitude near or below zero can arise from noise. This local model ignores internal binary light travel, additional bodies, stellar surface structure and long-term evolution. It cannot establish a planet or give a general upper mass limit.

## Reproduce

Use this directory with the Python packages in the [README](README.md).

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    c++ -O3 -std=c++17 -shared -fPIC cmthree.cpp -o cmthree.so
    python cmthree.py
    python cmthreecheck.py

## Observed result

**No positive mass signal.** With the [analysis choices above](https://github.com/Krishiv-Thakuria/wonder/blob/2cdc87c8f871e3652e0eec451e616e1f9e173ffa/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMTHREE.md), raw timing residuals have 2.21 seconds RMS. The signed projection is −0.92 in units of the one Jupiter mass pattern. Its sector jackknife standard error is 0.82. Eight of 21 sectors give a positive projection. Omitting any one sector gives −1.45 to −0.59. Negative values describe noise or a mismatched waveform.

| Assumed mass in Jupiters | Projected signal in template units | One-sided sector sign tail |
|---:|---:|---:|
| 0 | 0 | 0.864 for a positive excess |
| 1 | 1 | 0.016 for a deficit |
| 3 | 2.99 | 0.000113 |
| 6 | 5.94 | 1 / 2,097,152 |
| 13 | 12.72 | 1 / 2,097,152 |
| 30 | 28.48 | 1 / 2,097,152 |

Every sector's projection fell below the reference 13 Jupiter mass prediction. I enumerated all sector sign patterns. The smallest possible tail means all sectors agree in sign under the test assumptions. It is not the probability that the object has this mass or the probability that this is a planet.

Across all 17 trajectories the signed amplitude for the main timing reduction ranges from −0.92 to −0.26. A quadratic drift makes the one Jupiter mass deficit much less persuasive (tail 0.168), as does using only secondary eclipses (0.133). Omitting all slope terms gives an artificially precise result because the local initialization holds the stellar orbital period fixed. Disregard that case for mass inference. What survives these tests is tension with a very massive companion along the proposed trajectory. A planet of a few Earth masses would be far below the timing sensitivity.

[Projection tests](cmweigh.csv) · [Contributions by sector](cmweighlocal.csv) · [Code](cmweigh.py)

    python cmweigh.py

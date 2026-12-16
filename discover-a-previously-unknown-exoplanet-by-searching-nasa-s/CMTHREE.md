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

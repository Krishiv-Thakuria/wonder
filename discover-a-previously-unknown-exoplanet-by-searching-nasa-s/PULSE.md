# Can early radio pulses predict a later wobble?

A small companion makes its host move. If the host is a pulsar, that movement changes the light travel time and hence the arrival time of its radio pulses. I searched [NANOGrav’s 15-year timing data](https://doi.org/10.5281/zenodo.16051178) for periodic delays. The [11-year search](https://doi.org/10.3847/2041-8213/ab8121) is a useful benchmark. This search can identify interesting signals even if no transit is visible. Timing evidence alone cannot satisfy the original transit criteria.

## Results from the earlier dates

I fixed **124 predictions on 33 pulsars**. The strongest fitted fraction of early variance is 7.06% on J1747−4036 at 26.71594 days, with a delay amplitude of 0.671 microseconds. The period, phase and amplitudes were chosen by a wide search. This is a forecast to test, with no evidence yet for a planet. Timing noise, the propagation of radio waves through plasma, sampling and the timing solution can create or suppress periodic patterns. The [original timing analysis](https://doi.org/10.3847/2041-8213/acda9a) used the entire time span, including the later times reserved here.

* Read the [68 epoch-averaged series](pulseinfo.csv), splitting each by elapsed calendar time at 68%. Round MJD to the nearest integer to keep one day together. Use the full archive for availability, uncertainties, published parameters and integrity checks. Only the [earlier residuals](pulseearly.csv) enter this search. The later values are omitted from the search files. Fifty pulsars have a binary orbit in the release.
* Require 55 early dates, 24 later dates and 720 days of early span. Of 35 such pulsars, [33 have allowed frequencies](pulsecoverage.csv). These contribute 8,858 earlier and 5,945 later radio observations on 4,966 and 3,473 pulsar-days, respectively. Multiple frequency bands can share an epoch.
* Search 22–650 days with at least five early and two later cycles. Exclude frequencies within 1.25 early frequency resolution elements of annual and semiannual terms. For known binaries, search periods below 0.15 or above 3.5 times the binary period as a heuristic. No dynamical stability guarantee follows from those boundaries.
* In each subset independently, project out a quadratic, radio band offsets, inverse-frequency-squared delay and drift, annual, annual drift and semiannual terms, plus the binary frequency and first harmonic when applicable. The radio bands are divided at 600, 1,000 and 1,800 MHz. Use the released whitened residual when supplied. Otherwise use the one released series. Add half the median formal error in quadrature, divide the weights across measurements on a single date and robustly reweight three times around the nuisance fit.
* Fit sine and cosine in the same projected coordinates on a grid spaced by 1/14 of an early frequency resolution element. Refine local frequencies and keep up to four separated by at least 1.6 such elements. The [prediction table](pulsepred.csv) uses MJD − 56,000 for time and microseconds for coefficients. Reference minimum masses assume a circular orbit about 1.4 solar masses. They ignore other components of a binary, orbit inclination and attenuation by the timing solution.

## Sensitivity check

At three permitted periods per pulsar I added known sinusoids to the earlier released residuals and repeated the search. I required the leading result to match within a quarter frequency resolution element, correlate above 0.8 with the injected delay on those dates, and recover 0.5 to 1.5 times its amplitude. [94 of 99 tests](pulseinject.csv) succeeded at a reference mass of 0.001 Earth masses and 99 of 99 at 0.01. This is a software and sampling check. The injections occur after the original timing solution and noise fitting. They cannot establish an astrophysical completeness limit.

## Fixed test on later dates

Project the predicted time series through the new nuisance fit without adjusting its phase or amplitude. For each 60-day block sum the products of weighted projected delays and observed residuals. Divide the sum by the Euclidean norm of the block totals. Compare with 65,536 calendar sign draws shared across all forecasts, taking the maximum per draw. Repeat with 120-day blocks. Require a plus-one upper-tail fraction at most 0.05 in **both** comparisons. This approximates correlated noise and can miss correlations on longer timescales.

Also require a positive reduction in squared error at the original amplitude, a fitted amplitude factor between 1/3 and 3, positive projections in both chronological halves, after removing the best 60-day block, and on the unwhitened series. Require positive contributions below and above 1 GHz when each has eight eligible dates. These broad splits cannot prove the delay is independent of radio frequency. A pass needs further analysis of propagation, observing schedule, orbital aliases and external timing data.

The fixed prediction SHA-256 is

    9e2422a3d82fe24268393cd023651e5eb52266811107c9db43bca6c28e8948bd

## Reproduce

Offline from the supplied earlier residuals run

    python pulsescan.py && python pulseinject.py

To reparse the release first run pulsefetch.py and pulseinput.py. For the chronological test use the published predictions and run

    python pulseinput.py --test
    python pulsecheck.py

The archive checksum is verified before reading the ASCII residual and parameter files. Credit to the NANOGrav Collaboration, [15-year release, pulsar timing v2.1.0](https://zenodo.org/records/16051178), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The CSV tables reorder dates, shift the time origin, split the time series and repeat unwhitened values in the whitened column when only one series is available.

# The 26-day prediction at a different telescope

**No independent confirmation.** I used the [Parkes Pulsar Timing Array third release](https://doi.org/10.1017/pasa.2023.36) to test a [timing wave on J1909−3744](PULSETEST.md) selected using North American observations. The forecast has a period of 26.006798766 days and amplitude +12.57 ns at a fixed phase. The sign matters. Timing data from Australia, including observations over the same years, do not reproduce it. Results are sensitive to the treatment of radio-frequency effects.

## Fixed comparison

I kept the predicted phase, amplitude, and frequency throughout. I calculated a signed amplitude to see whether the measured signal agreed with the prediction. A fit with the predicted amplitude imposed increases the weighted squared error by 0.48% overall. It also increases it in each half separately.

| Parkes dates | Visits | Fitted amplitude in ns | Block error at 60 days | Block error at 120 days |
|---|---:|---:|---:|---:|
| All | 2,105 | −34.10 | 13.50 | 11.03 |
| Earlier half | 850 | −5.43 | 17.15 | 15.72 |
| Later half | 1,255 | −57.89 | 15.20 | 12.12 |

The [visit table](parkvisits.csv) combines arrival measurements within one hour of the start of each receiver/backend visit with inverse variance weights. It covers 1,026 rounded MJD dates. Apply [the same timing nuisances and reweighting](PULSE.md) to the projected observations and fixed wave. Use the scatter of the block contributions to the fitted coefficient, conditional on these weights. [The full comparison](parkcheck.csv) also shows the calculation before the spin precision correction. I refit each time after [omitting one year-sized block](parkstress.csv). The full visit estimate ranges from −38.13 to −24.33 ns.

## A separate check for radio propagation effects

Propagation through charged particles delays lower radio frequencies more. I kept [399 dates](parkdaily.csv) with a ratio of at least 1.4 between the highest and lowest observed frequencies. Each day I fitted a constant and an inverse frequency squared term to the timing residuals and separately to the projected prediction. The intercepts estimate the frequency-independent part. This test assumes negligible changes within that day.

The [simple fit](parkdispersion.csv) gives −52.78 ± 64.04 ns using 120-day errors. A few large daily residuals have considerable leverage. Applying the same robust weighting and timing nuisance model to the intercepts gives **−0.62 ± 16.74 ns**. Omitting one year-sized block at a time changes this robust result from −6.08 to +4.19 ns. These errors leave room for a signal the size of the forecast. The change in result with method argues against interpreting the initial opposite sign as a new physical signal.

## Precision and limits

I used 9,644 arrival times with the [published model](https://github.com/danielreardon/PPTA-DR3/tree/fdbe6eb1c86d4c6cf2f1f518711e44ad1a9fd3fa/analysis_codes/data/all), mapped each matching instrumental jump to its own flag, treated the time scale as TCB and used PINT's conversion to TDB and the ELL1 binary model. I used [JPL DE436](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de436.bsp) and [IPTA clock corrections](https://github.com/ipta/pulsar-clock-corrections/tree/4ce03616a02136a5e519c900c7bb8a2cdba66331/T2runtime/clock) with TT(BIPM2020). The source files and hashes are in [parkprep.py](parkprep.py).

This machine lacks extended floating-point precision for PINT. I recomputed the spin phase using both parts of each barycentric Julian date and 40-digit decimal arithmetic, retaining the PINT delay model. I subtracted the ordinary spin phase and converted the difference to a time correction. The correction's standard deviation was 183 ns. After projecting away the 50-column weighted timing design, the scatter fell from 389 to 336 ns, compared with 333 ns in the released model. The reduced chi-squared was 12.16 compared with 11.89. The timing conventions are approximate. PINT reports differences in time-ephemeris and frequency handling, and the linearized refit does not include the full stochastic noise model. Results can vary by software version and platform.

I projected the prediction through the identical timing fit. Its weighted RMS after projection is 7.36 ns. No trial period adjustment or residual-based rescheduling was made.

## Reproduction

Run the comparison from the supplied derived tables with the project dependencies.

    python parkcheck.py && python parkdispersion.py && python parkstress.py

To regenerate the inputs from the original files, install pint-pulsar 1.1.8 in a clean Python environment with the project dependencies. Run parkprep.py first. The pulsar package is [PINT](https://nanograv-pint.readthedocs.io/). Source credit to the Parkes Pulsar Timing Array team and the Murriyang telescope at CSIRO's Parkes Observatory, and to NANOGrav for the comparison wave.

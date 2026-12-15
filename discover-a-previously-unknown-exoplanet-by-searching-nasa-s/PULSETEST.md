# A 26-day signal depends on the radio receiver

**None of the 124 forecasts cleared the full [fixed test](PULSE.md).** Nine met its consistency checks. The largest score on the later dates was for J1909−3744, whose prediction was also the leading early wave on that pulsar. It passes one randomization and fails the other. The earlier overall leader, J1747−4036, recovers only 4% of its projected amplitude in the later whitened series.

## What almost passed

The [forecast](pulsepred.csv) for J1909−3744 has a period of 26.0067987662 days and amplitude 12.574 nanoseconds. On the 300 reserved dates it recovers 1.006 times that amplitude in the whitened data and 0.760 in the unwhitened data. This is a conditional result from a large search. The [later measurements](pulselate.csv) were used upstream in producing the published timing solution.

| Calendar blocks | Observed score | 95th percentile of maximum | Maxima reaching it out of 65,536 |
|---|---:|---:|---:|
| 60 days | 3.228 | 2.899 | 437 |
| 120 days | 2.535 | 2.708 | 9,637 |

The [fixed test](pulsetest.csv) also requires the signal to have the predicted sign in both broad frequency bands. The low band contributes −0.117 and the higher band +1.123 to the 1.006 recovered factor. A true change of path length should affect both bands.

## Back to the individual radio frequencies

I used a different aggregation of the same data. I combined [676,472 channel measurements](pulsechannel.csv.gz) into 14,775 visits by receiver and backend, with inverse formal variance weights and at most 30 minutes between the first and last sample in a visit. I then refitted the nuisance model separately on each radio system with at least 28 dates and measured the amplitude in the original phase. The errors below use residual scatter grouped into 90-day blocks, keeping the weights and nuisance fit fixed.

| Receiver and backend | Earlier amplitude (ns) | Later amplitude (ns) |
|---|---:|---:|
| Rcvr1_2_GUPPI | 19.75 ± 5.88 | 22.04 ± 6.25 |
| Rcvr_800_GUPPI | 1.56 ± 4.76 | −0.77 ± 4.60 |

The [receiver breakdown](pulsebands.csv) suggests checking observing cadence, propagation effects, the fitted dispersion model and instrument differences. The radio systems have different dates and sensitivities. Errors can be correlated through the timing solution. This pattern is insufficient for a planet claim.

## External check to attempt

The [Parkes third data release](https://github.com/danielreardon/PPTA-DR3/tree/fdbe6eb1c86d4c6cf2f1f518711e44ad1a9fd3fa/analysis_codes/data/all) has a timing model and 9,644 arrival measurements for this pulsar. I checked that the records parse. Before calculating the timing residuals, keep the NANOGrav period, cosine and sine fixed. Check the time conversion, ephemeris, receiver offsets and residual scatter against the published model, which lists 0.333 microseconds. Apply the same nuisance projection to the observed delays and forecast. Use an effective observation per receiver visit, and report the fitted factor and errors using 60- and 120-day blocks. Look for agreement in the early and late halves. A null at insufficient precision would leave the origin open.

## Reproduce

Offline from this directory run

    python pulsecheck.py && python pulsebands.py

To regenerate the radio data, [fetch the verified release](PULSE.md), then run pulseinput.py with and without --test, followed by pulsechannel.py. Use the locked early prediction file. Data credit to NANOGrav, [15-year timing data v2.1.0](https://zenodo.org/records/16051178), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The CSVs contain splits and receiver averages of published residuals.

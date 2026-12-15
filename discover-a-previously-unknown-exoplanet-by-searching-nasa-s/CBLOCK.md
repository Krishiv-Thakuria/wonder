# Crossing times in 59 binary systems

I fixed **1,058 predictions before fetching test quarters**. These include brightening controls, stationary tracks in the first method and suspicious eclipse harmonics. Both scans use the [same training observations](cbfiles_train.csv). The sample has 61 systems. KIC 3953106 and 10215869 have one training quarter each and no forecasts.

| Search | Forecasts | Training windows | SHA-256 of predictions |
|---|---:|---:|---|
| [Original](cbpred.csv) | 586 | 6,943 | 430d57b74e59b0b4e3db602b138e5665ab89c97af077fc30789ab6afcbdb3e5b |
| [Revised](phasepred.csv) | 472 | 5,843 | 424843f74431af6238555d969ad1d4900d162253a0ceaa2e0b5286cf7140ddc3 |

## Do the methods predict the same nights?

I inverted each projected start and end time by bisection. Compare the two sets of actual intervals over BKJD 131–1591, including gaps when the telescope was off. The overlap is twice their intersecting time divided by the sum of their durations. Each forecast is compared to every same-sign forecast from the other method on that star.

In [known controls](controlagreement.csv) the two estimates for Kepler-47 b overlap by 70% and for Kepler-38 b by 85%. A spurious brightening on Kepler-38 also has 60% overlap. On [survey fields](cbagreement.csv), only three leading revised dips have overlap above 30% with any original dip. On KIC 6228703 and 9966115, the original runner-up gives 62% and 73%. For KIC 10549576 the two first choices give 78%, but the periods are 4.5003 and about nine stellar orbits and the leading brightenings agree too. I suspect a binary feature. Twelve original and one revised leading dips have a mean unit phasor magnitude over 0.95 in binary phase, indicating highly concentrated timings.

These comparisons use the training predictions only. No filter based on these observations is applied to the test. Follow the [original criteria](MOVING.md) and [both-method rule](BINARYPHASE.md). In addition to both separate reference distributions, [pool](cbjoint.py) both methods and signs by taking maxima at each matching randomization index. Check first moving ranks and all ranks separately. In each screen require no more than 408 of 8,192 maxima at least as high, three positive events in both reductions across at least two quarters, a weaker score of at least 3.5 and 2 after removing the strongest event. Reporting two screens does not provide a single survey-wide false alarm rate.

## Reproduction

Recompute selections, window scores and overlap from this checkout.

    python cbaudit.py --train
    python cbaudit.py --train --phase
    python cbjoint.py --train
    python cbjoint.py --controls

For the full runs, use the builds and training fetch in [BINARYPHASE.md](BINARYPHASE.md) and [MOVING.md](MOVING.md). After running cbscan.py and phasefields.py, regenerate the two window lists with the following commands.

    python cbtest.py --train
    python cbtest.py --phase --train

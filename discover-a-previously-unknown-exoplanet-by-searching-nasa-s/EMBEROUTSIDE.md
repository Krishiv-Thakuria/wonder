# When a white dwarf's pulse looks like a much longer orbit

The leading dip every 3 hours 58 minutes in TIC 153708460 almost vanishes after subtracting a 447.19-second oscillation learned **without any data at those predicted dips**. The candidate spacing spans 32.0002 cycles of that wave. This is [EC 04207−4748, a known pulsating white dwarf](https://www.aanda.org/articles/aa/pdf/2022/12/aa44198-22.pdf). Three other apparent periods also contain many cycles of short pulsations. The [known transiting planet WD 1856+534 b](EMBERCONTROL.md) retains its original score in the same test.

I selected nine conspicuous cases from the ongoing [medium-brightness search](EMBER.md) plus the known planet. I used only the training visit for each. This is an exploratory check. The earlier visits and the pre-existing decision criteria remain reserved for the group comparison.

| TIC | Initial period in days | Cycles of strongest wave | Initial score | Remove one wave | Remove six |
|---|---:|---:|---:|---:|---:|
| 153708460 | 0.165626 | 32.0002 | 12.72 | 2.86 | 3.56 |
| 101014997 | 0.171618 | 23.9999 | 15.70 | 1.77 | 1.89 |
| 267166357 | 0.167997 | 20.0005 | 13.10 | 3.67 | 3.66 |
| 58285090 | 0.263091 | 42.0016 | 10.30 | 5.29 | 1.32 |
| 61965938 | 0.284060 | 2.0007 | 18.76 | 15.95 | 6.47 |
| 52104043 | 0.200107 | 1.0003 | 15.18 | 9.39 | 5.30 |
| 425819601 | 0.179360 | 0.9875 | 10.01 | 9.56 | 6.03 |
| 1911836812 | 0.552505 | 1.9967 | 13.11 | 12.33 | 11.20 |
| 86408822 | 0.170068 | 6.0003 | 25.38 | 21.65 | 16.52 |
| 267574918, known planet | 1.407919 | 1.5910 | 12.95 | 12.94 | 12.95 |

The two remaining high scores deserve caution. TIC 86408822 is [WZ Sagittae](https://eprints.soton.ac.uk/496257/2/stae2279.pdf), an accreting binary. The search picked nearly three times its [known 81.63-minute period](https://vsx.aavso.org/index.php?revid=448364&view=detail.top). TIC 1911836812 has two broad waves per trial period, a crowded aperture and a preferred window of 1,100 seconds, the upper end of the search. It needs a direct source and shape test.

## Method

Mask every predicted event over a radius of about 1.8 window lengths plus two samples. Identify the largest sinusoidal term in the remaining aperture counts, using a Lomb–Scargle search from 1 to 600 cycles per day and refining the frequency locally. Fit both sine and cosine coefficients independently in aperture and corrected light, then identify another term from the residuals. After each step extrapolate the fitted waves into the masked windows and score the original period, epoch and width again. A nonsinusoidal stellar eclipse can survive this procedure. A large score by itself does not establish origin, uniqueness or planetary size.

[Inputs, filenames and checksums](emberoutsideinput.csv) · [Frequencies, amplitudes and residual scores](emberoutside.csv)

    python emberoutside.py

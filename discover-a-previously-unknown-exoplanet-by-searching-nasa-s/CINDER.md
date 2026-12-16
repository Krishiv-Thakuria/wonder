# Three false leads in crowded or noisy white dwarf fields

I checked three signals in the first half of the [medium-brightness search](EMBER.md) that persisted after removing six sinusoidal variations estimated away from the trial times. Each can be explained without a white dwarf planetary transit. Only the training visits enter these diagnostics. All the original predictions remain in the survey.

## TIC 1911836812, a neighboring eclipsing source

The [0.552505 day trial](EMBEROUTSIDE.md) has positive short-filter scores in all 40 usable cycles in sector 81. Folding the unfiltered aperture light at that period shows two much longer decreases. The primary and secondary depths are 6.3% and 1.44%. Their approximate widths at half depth are 88 and 111 minutes. Only 11.6% of the aperture light is assigned to the white dwarf.

I used the [two-minute pixels](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0081/0000/0019/1183/6812/tess2024196212429-s0081-0000001911836812-0276-s_tp.fits) for the same visit. For each event, compare the central 0.05 orbital cycles to two reference intervals at 0.11 to 0.193 cycles on each side. Fit a linear trend, spacecraft pointing terms and the central dimming. Take the pixelwise median across events and measure the center of the disappearing light. The raw file SHA-256 digest is `b807b2734d3311605b72838b589548a62085f8e973dcc484fdfae4ab3475c3e7`.

| Signal | Events | Distance to white dwarf in pixels at radius 2.5 | Range at radii 1.8 to 3.2 |
|---|---:|---:|---:|
| Primary | 40 | 0.88 | 0.77–0.94 |
| Secondary | 41 | 0.80 | 0.74–0.86 |

Both estimates lie close to several other stars including TIC 134057130 and TIC 1911836811. The maps indicate a blended eclipsing source. They do not unambiguously identify its host. The bootstrap scatter in the file ignores centroid bias from the observing aperture, optics, astrometric calibration and star positions. Catalog positions are approximately propagated to the sector date.

[Phase profile](cinderphase.csv) · [Stars](cinderstars.csv) · [Pixel coordinates](cinderpixel.csv) · [Primary](cinderfirst.csv) · [Secondary](cindersecond.csv) · [Positions and aperture losses](cinderfit.csv)

## Two other high scores

**TIC 154903874** is [EGGR 436](https://simbad.u-strasbg.fr/simbad/sim-basic?Ident=EGGR+436). Two bright spikes at BTJD 3636.358 and 3640.383 inflate the left reference windows for the 2.012148-day signal. The reference means are 244 and 361 electrons per second, although the medians are only 91 and 95. The corresponding central medians are 94 and 92. I replaced just six strong upward outliers in both channels with local medians using an eight-scatter cutoff in aperture light. The score fell from 7.90 to 4.34. The spikes themselves remain unexplained.

**TIC 30714849** has a predicted period of 3.786268 days. The 18-minute filter caught part of a longer drop. I fitted a local line 2.5 to 5 hours away on both sides and measured median loss 0.1 to 1.4 hours after the predicted time. The three usable odd cycles show 10.14%, 10.27% and 10.04% losses. The one usable even cycle shows a 0.65% increase. The white dwarf contributes an estimated 1.7% of the aperture light. Even complete obscuration of that star falls well short of the observed dimming under the reported dilution. A deeper eclipse in a neighboring system is plausible.

[Training inputs](emberflareinput.csv) · [Individual windows](emberflash.csv) · [Nine-minute bins](emberflashbins.csv) · [Longer event checks](emberbroad.csv)

## Reproduce

The two commands use the published forecast subsets, retrieve only the indicated training data and never require the earlier comparison visits.

    python cinder.py
    python emberflaretest.py

The optional [screening code](emberpeek.py) reads per-target results produced by [the training run](emberrun.py) and checks the highest-scoring eligible dimming for each available star. It does not alter survey selection.

    python emberpeek.py medium

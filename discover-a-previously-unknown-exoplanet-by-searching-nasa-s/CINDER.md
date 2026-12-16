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

## Can the same loss be measured from both sides?

I took two more training signals and split their reference windows. I measured the dimming from before each event and again from after it, using the original windows and scoring procedure. For each side and each channel I estimated its own scatter across all eligible times. Both sides of a real dip should see a reduction, though the individual scores can be lower because the reference has less data. The known planet is a comparison.

| TIC | Period in days | Events | Both sides | Before only | After only |
|---|---:|---:|---:|---:|---:|
| 267574918, WD 1856 b | 1.40792 | 13 | 12.95 | 10.83 | 11.54 |
| 1859153737 | 5.98825 | 5 | 7.86 | 2.35 | 7.95 |
| 320323992 | 0.24291 | 65 | 36.19 | 8.26 | 8.82 |

For **TIC 1859153737**, the first central measurement averages 2,943.5 electrons per second in the aperture. The references average 2,944.0 before and 3,048.4 after. The last event shows a similar jump. These two events each hit the per-event cap of eight with the combined reference. All five centers are slightly fainter than both references, but the before-only comparison is weak. The two jumps dominate this clock. The cause of the jumps is unknown.

For **TIC 320323992**, the apparent event has a companion half a cycle away. The raw light drops 13.9% and 13.4% from the median around phases 0.25 and 0.75. Both depressions are about 58 minutes wide at half depth in 200 phase bins. This broad double wave looks much more like a stellar signal than a sequence of isolated 18-minute dips. The aperture includes other sources.

These checks used the discovery visits only. Both forecasts stay in the survey with the original decision rules. Run [emberflank.py](emberflank.py) with [three training rows](emberflankinput.csv). [Individual windows](emberflank.csv) · [Phase bins](emberflankbins.csv)

## Which star dims every 4.29 hours?

The training light curve of **TIC 402365398** has a score of 39.42 at 0.178935 days. All 117 events score positively against each side. In 240 phase bins, the trough is about 86 minutes wide at half depth. Even the widest template in this survey spans only 18 minutes.

For each cycle I subtracted the central sector 71 image from the average of images taken on the two shoulders near half a cycle away. I located the missing light by taking a signed, flux-weighted center around the midpoint of the two bright stars. Across three aperture sizes, the missing light lies **1.08 to 1.17 pixels from the white dwarf** and only **0.09 to 0.22 pixels from TIC 402365399**, a brighter star 25 arcseconds away. The difference in location persists on both odd and even cycles. The two median losses are 34.6 and 31.5 electrons per second in the standard aperture. A blended variable star with alternating minima is a good explanation. Bootstrap scatter in the table measures repeatability only. The aperture dependence is larger.

[Pixel analysis](emberwhich.py) · [Per-pixel differences](emberwhichpix.csv) · [Centers from six subsets and three combined measurements](emberwhich.csv) · [Catalog identification of the white dwarf](https://simbad.idia.ac.za/simbad/sim-id?Ident=PG+0317%2B196)

### Four other training signals

* **TIC 333323257** is [V455 And](https://simbad.harvard.edu/simbad/sim-id?Ident=V%2A+V455+And). The search locked onto a 243.257-minute cycle. Dividing by six gives 40.543 minutes, matching the [known double wave of the cataclysmic binary](https://academic.oup.com/mnras/article/432/3/2596/1749957).
* **TIC 194436160** shows two broad troughs about half a cycle apart. The first has a half-depth width of 97 minutes. **TIC 203054851** has a 114-minute trough and the before-only score is negative. Both used the widest template.
* **TIC 1989330796** has four apparent events. The typical loss of 106 electrons per second exceeds the roughly 32 attributed to the target by the archive's crowding estimate. Local changes and contamination are severe. The phase bins are too wide to resolve a four-minute event here.

The half-depth measurements use the 95th percentile of the binned curve as the high reference and the median of the three central bins as the low reference. These inspections use only the discovery visits. Keep the same predictions in the earlier-visit test even when a competing explanation is known.

    python emberwhich.py
    python emberblend.py

[Fast light curve analysis](emberblend.py) · [Input](emberblendinput.csv) · [Measurements](emberblend.csv) · [240 phase bins](emberblendbins.csv) · [Individual events](emberblendwindows.csv)

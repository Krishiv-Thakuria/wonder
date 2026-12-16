# Can we see a faint transit inside a deep eclipsing binary signal?

TESS sector 105 sees a striking signal near TIC 404156391. The strongest short filter finds a sequence of 19 dips with period 1.172 days. But only 1.63% of the raw aperture light is assigned to the white dwarf. More than 40% disappears in the deepest eclipses.

The [bright neighbor TIC 404156386](https://wrap.warwick.ac.uk/id/eprint/170014/1/WRAP_Theses_Bryant_2022.pdf#page=157) was previously identified as an eclipsing binary. I measured the times of 18 well sampled eclipse bottoms. Alternating sets have median fitted minimum count rates of 7,202 and 7,986 electrons per second. Fitting separate midpoints with a shared period gives **2.344446 days**. The short filter had seen features of these long eclipses. Its 6.7-minute width does not measure their duration.

### Remove the binary and look again

1. Predict each eclipse from the median of the other cycles of the same parity. Interpolate onto the actual timestamps and subtract this prediction. All events inform the global clock, but each shape estimate excludes the event being cleaned.
2. Run the original [20-second search](EMBER.md) again. Nine predictions of either sign survive the initial cuts. Two near 4.59 days depend heavily on the same brightenings near BTJD 4224.36 and 4228.96. The latter starts in the reference interval, as in the [other field](GLINT.md).
3. Mask rapid positive excursions in both reductions, excluding six minutes before to 26 minutes after. This keeps 91,805 of 93,251 measurements. The largest dip score falls to 6.77, below the threshold of 7.6. **No signal passes the initial cuts after cleaning this field.**

### What could the search still find?

I inserted artificial transits at four periods from 0.396 to 3.179 days into the original measurements before estimating the clock or making masks. The assumed white dwarf is 0.012 solar radii, 0.6 solar masses. I used the pipeline crowding factor for the available flux. A match requires phase agreement to 0.6 duration and period agreement to one duration over the observation span.

* For a planet of 0.92 Earth radii all four injections rank fourth for dips in the original data and first after removing the binary. All four remain first after masking flashes.
* For 0.45 Earth radii none of the four is recovered in the first eight dips by any version. This small experiment cannot rule out such planets.
* The flare mask alone keeps the known WD 1856+534 b signal in first place. It does **not** detect the weaker flashes in the heavily diluted [WD 2153−512 field](GLINT.md). The thresholds were chosen after examining these observations, so the tests are exploratory.

[Initial search](full404.csv) · [Measured binary clock](eclipse404.csv) · [Residual peaks](residual404.csv) · [Contributing events](cool404_events.csv) · [Cleaned scans](coolscan.csv) · [Injected before and after subtraction](inject404.csv) · [Injected after both steps](cool404.csv)

    c++ -O3 -std=c++17 phase109.cpp -o phase109
    python eclipse404.py --inject
    python cool404.py

The earlier fast sectors remain reserved for the original comparison. Data from NASA TESS via MAST at STScI.

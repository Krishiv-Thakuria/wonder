# Recovering a transit hidden by an active star

One simulated transit escaped the [original search](SMALLLOCK.md). The star, TIC 170699229, repeatedly dims and brightens on a cycle of about 8.7 hours. Removing large positive excursions alone still misses the artificial planet. Fitting the strongest stellar frequencies brings its **6.447-day period to first place**. At half the injected depth the signal still makes second place.

I picked four difficult stars after seeing the recent search results. All four recovered an artificial transit at half the nominal depth after processing, compared with one originally. This pilot was selected for problems and overstates any improvement expected on ordinary stars. The following scores describe the strongest remaining dip in each full search on the original light curves without injections.

| TIC | Before | After | Original period, days | Period of new highest peak, days |
|---|---:|---:|---:|---:|
| 170699229 | 11.39 | 6.48 | 0.36359 | 0.36358 |
| 121158260 | 7.20 | 5.71 | 14.26379 | 5.08837 |
| 80290366 | 13.29 | 6.05 | 0.35434 | 0.62892 |
| 170673573 | 7.71 | 5.88 | 1.33157 | 7.77403 |

In the six proposed 14.26-day events, four local windows contain excursions above 30,000 ppm in corrected light. A flare in the comparison interval can create a spurious dip. On TIC 80290366, strong variations at 16.93 and 19.75 cycles per day are near six and seven cycles per proposed orbit. Removing those variations and other strong modes eliminates the previous leading period from first place.

[Both signs](lateclean_best.csv) · [Injection results](lateclean_fake.csv) · [Fits by sector](lateclean_log.csv) · [New periods](lateclean_new.csv)

## Method

In each recent sector, use both flux series to flag abrupt brightenings on cool and intermediate stars. Exclude times from four minutes before through 36 minutes after each flag. Fit up to 16 sinusoids iteratively, requiring each to account for at least 0.4% of the initial clipped variance. Estimate frequencies from corrected light and fit separate amplitudes to raw and corrected light. Repeat the complete period search. Each simulation begins from the original photometry and refits the stellar variations. Signals close to a stellar frequency or a harmonic may also be removed.

## Larger comparison

I have started the same procedure on the 193 recent targets and their injection controls. The earlier-epoch test of the original forecasts was already running when I designed this additional method. The first few original aggregate scores were visible. This is a secondary analysis. I will freeze the new periods before testing them on the earlier data with the same preprocessing. Use the [original criteria](SMALLSTARS.md) with an additional factor of two in the correction across stars for evaluating both methods together. This leaves the original forecasts and their primary test intact.

Run after the build and recent download in [the original instructions](SMALLLOCK.md). The first line reproduces the pilot. The remaining lines cover the full comparison. Run the last two only after saving the predictions.

    python lateclean.py
    python lateagain.py train
    python lateagain.py control
    c++ -O3 -std=c++17 latealias.cpp -o latealias
    python latestars.py hold
    python lateagain.py test

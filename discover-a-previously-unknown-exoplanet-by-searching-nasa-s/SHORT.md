# Looking for very short orbits in the masked host sample

I searched for periodic dimming and brightening in the same [93 fields](additional.tsv) as the [companion search](COMPANIONS.md), shortening the period range to 0.22–1.25 days. I kept the last third of each star's sectors aside, rounding to the nearest whole sector. The same dates have been used for other searches, so this is a test of this selection procedure.

## Method

* Apply the catalog masks, average to ten minutes and remove a running median, then subtract a 51-sample running median and clip at five robust standard deviations.
* The [C++ scanner](rapidbox.cpp) folds the data with logarithmic period steps corresponding to about 0.009 days of accumulated drift over the observing span. It evaluates six box widths (5 to 24 phase bins of about six minutes) and both signs in one pass. The maximum permitted box length is 16% of the orbit.
* Reject simple period ratios to a catalog signal. Refit individual event depths in the local windows. Penalize strong features opposite the predicted timing. Keep five peaks per sign per host, then score those timings unchanged on the reserved data.
* As a numerical check I injected a 240 ppm box every 0.54257 days into synthetic noise. The solver returned 0.542551 days. The independently computed weighted depth score agrees to better than 0.01.

## Results

All [930 retained trials](rapid93.csv) have at least five windows in the reserved sectors. Only one dimming passes a score of three in both training and testing. Three brightenings also pass. The dimming is at TIC 229455001 every 1.076602 days. Its estimated depth is 54 ppm in training and 45 ppm in the reserved data. Applying that timing to 26 earlier sectors gives −7 ppm over 525 windows, local score −1.19. This first historical check offers no support.

```sh
c++ -O3 -std=c++17 rapidbox.cpp -o rapidbox
python rapidhost.py 93
python rapid_report.py
python rapid_old.py
```

The first search fetches the same data as companions.py. The historical test reads the committed trial table and retrieves the earlier products for the top six trials of each sign.

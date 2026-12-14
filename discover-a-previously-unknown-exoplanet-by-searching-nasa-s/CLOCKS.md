# Could an unrelated star explain either dip?

A signal with the same timing in a different star can reveal light leaking into the extraction or a detector artifact. We tested the 2.461786-day signal in [TOI-1438](TOI1438.md) and the 11.667682-day signal in [TOI-6257](TOI6257.md). The period and phase alone returned apparent matches. Their positions and event dates make a direct explanation unlikely.

## Timing and location

Use the [56 overlapping public TESS searches](audit1438.csv) that cover the TOI-1438 observing seasons. We read **222,427 positive-period rows**, including multiple reports of the same source. Also check positive periods from ExoFOP TOIs, community candidates and NASA composite planet records. The planet extract has no epoch, so it contributes only to the period screening. A catalog search can miss unpublished or unlisted detections.

For a catalog period near i/j times the trial period, allow all reduced fractions with i and j from one to four. Require the implied drift over 1,900 days to be at most two trial durations. Compare the catalog center closest to the middle reference date against the grid with spacing equal to the trial period divided by j. Require an offset of at most half a trial duration. The [comparison table](matched_clocks.csv) retains all close periods and all entries on stars in our 126 arcsec local lists.

* None of the 41 listed sources around TOI-1438 or 47 around TOI-6257 had such a close period. Across all fields, **six other identifiers** passed both cuts for TOI-1438 and **two** for TOI-6257. All were pipeline threshold crossings. Overlapping reports count once per identifier.
* The only match near the actual TOI-1438 period at a 1:1 ratio, TIC 212950885, is 94.86 degrees away. The nearest harmonic match, TIC 259126549, is 6.64 degrees away with dips about every 7.385 days. Removing 98 possible overlaps leaves 192 TOI-1438 windows at **107 ± 19 ppm** corrected. This calculation reuses the original [event depths](event1438.csv).
* Excluding all windows when any matching object shared the same camera and CCD leaves 154 windows at **112 ± 22 ppm** corrected and **118 ± 21 ppm** raw. Excluding the entire camera instead leaves only 21 windows at 63 ± 86 ppm corrected. The latter is inconclusive. Three short or nearly equal periods overlap every window in timing alone.
* Both TOI-6257 timing matches lie more than 140 degrees away. Neither shared a camera in any usable sector. Removing every possible overlap in time with either leaves 18 positive dips in 20 windows and **264 ± 55 ppm** corrected, using the [binned depth series](guard6257.csv).

The [screen](screen_clocks.csv) uses nominal [TESSCut camera footprints](foot_clocks.csv) and keeps track of all reported timing solutions. Windows overlap if the center distance is below the sum of half durations plus 30 minutes. The uncertainties above are standard errors of the remaining events without corrections for selection, time correlations or extrapolation. This only tests listed signals. It cannot exclude local or instrument-wide problems.

## A specific test of the one-third period

TIC 258830104 lies 7.33 degrees from TOI-1438. Its sector 78 report includes a third signal at 0.820555 day, 0.58 hour duration, 4,622 ppm depth. The star also has much deeper events spaced approximately 1.06526 days apart, with secondary eclipses about half a cycle later. We used [ten sectors](alias1438.txt) and removed windows centered within 3.36 hours of either large eclipse. A local quadratic plus a trapezoid measures depth in corrected and raw two-minute flux.

| Timing | Windows outside sector 78 after cuts | Corrected mean, ppm | Raw mean, ppm |
|---|---:|---:|---:|
| Reported 0.820555 day | 118 | −110 ± 307 | −103 ± 304 |
| Exact third of the TOI-1438 period and matching phase | 122 | −88 ± 309 | −64 ± 306 |
| Actual TOI-1438 period and phase | 42 | 102 ± 529 | 103 ± 517 |

The [reported short signal](alias_summary1438.csv) fails to repeat at that depth in [other windows](alias_events1438.csv). At the reported times even the original sector has just ten clear windows and 485 ± 1,071 ppm after masking. A single-sector period may be imprecise. The check cannot exclude weaker variability or different timing.

## Reproduce

Recalculate the positional and date exclusions offline with the first command. The second fetches the ten two-minute files. To rebuild the timing table and coverage from live archives, also run the remaining commands. The catalogs change and can return additional rows.

    python clock_screen.py
    python alias1438.py
    python catalogs.py
    python archive1438.py
    python match_clocks.py
    python clock_sky.py
    python clock_screen.py

# Is the 27.93-day signal already in the catalogs?

I did not find it in the sources below. **This does not establish priority.** There are prior searches for planets around this binary and several proposed or disputed companions. The target has also triggered the TESS pipeline many times.

## What the searches returned

I looked up TIC 199574208 and four other identifiers near the binary (199574209, 199574210, 199574211, 1201149666). [The 137 input snapshots](cmchecked.csv) include 134 TESS Data Validation summaries at [MAST](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) plus the ExoFOP TOI and community TOI tables and the NASA Exoplanet Archive composite planet table. The last three are downloads from Dec 13, 2026. A refresh attempt at ExoFOP returned HTTP 503, so I used the saved snapshots. Identifiers can change or refer to the same underlying light. This is an identifier search, not an all-sky ephemeris match.

* There were no matching identifiers in the three planet and candidate tables. The pipeline summaries have [270 detections](cmcatalog.csv) on these five identifiers. There are 112 on CM Dra itself, including many harmonics of the stellar eclipses. These counts include reprocessing and repeated detections.
* No detection has a period within 1% of the 27.9332-day trial. The closest for the binary itself is 23.125 days. Across all five, only a 6.97639-day trigger in sector 49 approaches one of the other ratios checked (quarter, third, half, twice, three or four times). It is also 5.5002 binary periods. Its duration is 15 hours and there were no sampled candidate windows in that sector.
* I [compared individual times](cmoverlap.csv) in the pipeline ranges with the [full crossing windows](CMWINDOW.md), allowing half of each duration plus eight minutes for rounded epochs. The 23.125 and 18.0913-day detections on the binary overlap none of the 14 covered windows within their sector range. The 3.80469 and 3.80527-day triggers overlap seven and five of 30 respectively. Both are near three stellar periods with reported durations over 12 hours. They do not predict the pairs of hour-long dips. This check uses rounded linear ephemerides, so a period error can accumulate. The files do not identify which individual cadences contributed to each detection.

## Existing work

The [TEP team's candidate table](https://research.iac.es/proyecto/tep/papers1999/tdapaper_html/apjpaper99final.html) lists nine historical transit periods up to 26.44 days, including their 22.57-day follow-up target. None matches this clock. [A study of eclipse timings](https://arxiv.org/abs/2507.17035) considers a much longer variation and magnetic activity. The earlier TEP work also illustrates an important risk here. A period near a multiple of the binary period needs direct tests against the eclipses and stellar activity.

## Reproduce

    python cmoverlap.py

That recomputes the timing comparison from the shared detections. To update the search from the [MAST file list](sources109.txt) and live catalogs, run these commands in a clean checkout. Catalogs change. The code accepts previously downloaded toi.csv, ctoi.csv and ps.csv in the working directory.

    python cmcatalog.py
    python cmoverlap.py

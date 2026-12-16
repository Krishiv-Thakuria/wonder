# Searching for very short eclipses around candidate white dwarfs

A small planet crossing a white dwarf can block a large fraction of its light for just a few minutes. We found **3,817 candidate hosts** with repeat twenty-second observations, including the [known control](EMBERCONTROL.md). The remaining [3,816 search targets](emberplan.csv) are split by brightness. This page records the selection and earlier-date test while the first search group runs. No earlier data on the search targets were used to choose these tests.

## Find compact stars observed in separate years or seasons

From [MIT's twenty-second target lists](https://tess.mit.edu/public/target_lists/target_lists.html), take sectors 27–109 inclusive. Keep a median listed T magnitude between 10.5 and 17.7 and at least ten sector numbers between earliest and latest appearances. This gives [7,303 distinct targets](emberpool.csv). The [manifest](emberlists.csv) records the 83 input files and hashes.

An attempted all-sky Gaia query exceeded the service time limit. Instead, look up the [TESS Input Catalog](https://tess.mit.edu/science/tess-input-catalogue/) properties of these targets, and use their Gaia colors, apparent magnitudes and parallaxes. Keep stars without a disposition flag with parallax above 2.25 mas and above ten times its listed error, G brighter than 17.8, and −0.95 < BP−RP < 1.45. Calculate absolute G magnitude as G + 5 log₁₀(parallax in mas) − 10. Keep objects fainter in absolute G than both 8.3 and 9.6 + 3.35(BP−RP).

This deliberately simple [selection](emberstars.csv) should include many white dwarfs. It has no extinction correction or spectroscopic confirmation. Reject an incorrect stellar interpretation before reporting a planetary radius. Removing TIC 267574918, the known planet used to test the method, leaves the following groups.

| Group | TIC T magnitude | Targets | Budget for false repeat tests |
|---|---|---:|---:|
| bright | below 15 | 307 | 0.025 |
| medium | 15 to below 16 | 712 | 0.015 |
| faint | 16 or fainter | 2,797 | 0.010 |

The [file plan](emberplan.csv) pairs the latest fast sector with the earliest for each target. Filenames use the sector and pipeline identifiers in the standard TESS light curve lists, with the fast product suffix. Check the downloaded TIC, sector and exposure length in the FITS headers. Missing products must be recorded and retried.

## Decide which predictions to test

Search the latest sector with the [control procedure](EMBERCONTROL.md). Keep up to eight dip periods and eight brightening periods. Forward both signs under identical conditions. Require the overall score to reach 7.6, both channel scores to reach 6 and the score after dropping the strongest event to reach 5.8. Require at least four usable windows with more than 60% of the combined scores of the predicted sign. Publish the group's predictions before using the earlier sectors.

## Test a repeat

Use only the earliest listed fast sector of each forwarded star. Use the bounded period adjustment in the control procedure with the original epoch and width. Require a score of at least 6.4, at least 4.5 after dropping the strongest event, and at least 5.5 in both channels. Require four usable events and more than 60% with the predicted sign in both channels.

For each survivor generate 131,072 schedules by independently moving each orbital cycle by up to half a period in either direction. Keep that cycle's shift fixed for every allowed timing correction and maximize the score over those corrections again. Verify that the zero shift reproduces the original score. Multiply the plus-one tail fraction by the number of forwarded clocks of either sign across the entire brightness group. Compare it to the group's budget. This correction is conditional on independent earlier data and a valid randomization model.

On the [known control](embernull.csv), no simulated schedule equaled the top dip score in either earlier sector. This check does not reproduce time-correlated orbital or stellar variability. Repeating stellar pulsations, blended eclipsing binaries, instrumental cycles, and already known signals can all pass. A repeat needs separate inspection of the source, shape, possible alternate periods and literature before any discovery claim.

## Reproduce

With the packages in the README, reconstruct the star selection from the archived [TIC fields](emberprops.json) and run the control randomizations.

```sh
python emberstars.py
c++ -O3 -std=c++17 embernull.cpp -o embernull
python embertest.py control
```

For new downloads of the original metadata, run `python emberlists.py`, `python emberstars.py` and `python emberplan.py --fetch`. This last command also downloads the standard sector filenames. For searches, use the archived plan, compile the two programs and run one group at a time. The example uses bright. The other choices are medium and faint. The final command must follow publication of the predictions for a prospective test.

```sh
c++ -O3 -std=c++17 phase109.cpp -o phase109
c++ -O3 -std=c++17 embernull.cpp -o embernull
python emberrun.py bright
python embertest.py bright
```

The group scan resumes from derived tables in the working directory. A run from scratch may take hours and transfer several GB per group. The fast products are compressed locally after extraction. File hashes in the output are for the original FITS bytes.

### Working with limited disk space

Add `--stream` to the [training command](emberrun.py) to use each newly fetched file in memory, saving only its derived table and hash. Existing cached files remain usable. The clock-refinement step will retrieve any missing inputs for the selected signals. I compared the two paths on the sector 79 control FITS for WD 1856+534 b. All samples, metadata and all 16 prediction records agreed exactly.

Large derived tables can be split into gzip CSV files with repeated headers. Each part holds up to 5,000 records. The [packing tool](emberpack.py) checks a SHA-256 digest per uncompressed part and for the reconstructed table. For example, for a table called ember_medium.csv, use the first command to create the parts or the second to recover the table from those parts. Existing outputs must match.

    python emberpack.py pack ember_medium
    python emberpack.py unpack ember_medium

The same `--stream` flag works for [timing refinements](emberclock.py) and [testing](embertest.py). The refinement uses the current light curve in memory for consecutive proposals in the same field. Rerunning these paths on cached bright-group inputs reproduced all 142 extended forecasts, 142 scores and 9,987 individual event records exactly.

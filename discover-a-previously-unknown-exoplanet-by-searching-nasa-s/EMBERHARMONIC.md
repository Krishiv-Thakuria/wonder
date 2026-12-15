# Sixteen predictions from one rapidly varying white dwarf field

**TIC 149863849** generated eight dips and eight brightenings above the [initial threshold](EMBER.md) in TESS sector 104. The strongest dip would repeat after 27 oscillations of about 609 seconds. The second would repeat after 46. The object appears in a [published survey of pulsating white dwarfs](https://academic.oup.com/mnras/article/511/2/1574/6507582), with different periods on another date. The target contributes an estimated 8.6% of the aperture light here. The source of these particular oscillations is unresolved.

### Predict the apparent transits from the surrounding data

I hid every sample needed to measure the central and comparison brightness at all [sixteen predicted sequences](rapid_input.csv), with an extra margin. That left 54,920 of the original 97,583 samples. I found the strongest short oscillation in the remaining raw light, fit its amplitude separately in raw and corrected light, then repeated this process up to eight terms. I subtracted the predicted oscillations from all samples and remeasured the same windows.

* The leading dip score fell from 10.97 to 5.34. The second fell from 10.94 to 0.65. Even the strongest remaining score at any of the 16 original positions was only 6.44, below the 7.6 initial threshold.
* A new search across all periods after that subtraction still gives three passing signals. The strongest dip and brightening are both near 0.1693 days. An alternative [local prediction method](G29.md) yields six passing signals including dips at 0.32410 and 0.48615 days, both close to multiples of the same short oscillations.
* I repeated the eight-term test on WD 1856+534 b. The score for the known planet changed from 12.95 to 13.00 at the fixed prediction. A full search still ranked it first, with all thirteen events positive.

Selection used these observations. Masking selected windows can alter a fitted spectrum. This is a diagnostic, and all original predictions continue to the earlier observations unchanged.

[Oscillations](rapid_modes.csv) · [Fixed tests](rapid_fixed.csv) · [Full scan](rapid_scan.csv) · [Local prediction](rapid_learned.csv) · [Known planet](rapidcontrol_fixed.csv) · [Control scan](rapidcontrol_scan.csv)

### Why so many clocks?

On the full corrected data I found three strong frequencies fitting approximately 19, 21 and 23 cycles in 14,001.2 seconds. Independent local fits near those three frequencies imply 14,001.02, 14,001.45 and 14,001.22 seconds respectively. Additional weak frequencies sit near simple sums and doubles. Seven terms reduce the scatter of the folded averages from 13.60 to 2.04 electrons per second. The 3.89-hour fold was chosen after seeing the data. It describes the light curve and does not establish an orbital period.

![Measured brightness and seven harmonics](embercomb.png)

[Frequency fits and separate halves](embercomb.csv)

    c++ -O3 -std=c++17 phase109.cpp -o phase109
    python emberharmonic.py
    python emberharmonic.py --control
    python emberharmonic.py --learn
    python embercomb.py

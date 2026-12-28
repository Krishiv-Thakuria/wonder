# How surprising is the December pair?

Light fell, partly recovered and fell again. The two troughs near Mon-21 stand out among the four TESS windows we examined, whichever of four ways we measure the light. But a search of many possible dates can find pairs like this even if nothing is timing them. **The spacing alone is weak evidence that the same physical structure returned.**

![Five brightness averages on the observed Mon-21 curve and a comparison with simulated searches](results/doublet.png)

## Asking the same question on every date

The [first analysis](README.md#two-returning-blinkers) checked an event picked by eye and measured its timing. Here we scan the entire usable record at that position. The search design still benefits from having seen the pair.

1. Bin each aperture into half-hour medians. Divide by its sector median. At every possible half-hour boundary, measure five four-hour averages, equally spaced in time. For an attempted separation of 19 hours the averages are centered at −19, −9.5, 0, +9.5 and +19 hours.
2. Starting at the left, ask how much the brightness fell, rose, fell again and rose again. The smallest of these four steps is the score, expressed in percent of the sector median. A negative value means at least one step ran in the wrong direction. Require at least 75% of each averaging box and no continuous two-hour gap between the centers of the outer boxes. No removal of slow variations.
3. Search 18 through 22 hours in whole hours to include the 18.24 and 20.88 hour examples from 2008 in [Stauffer et al. 2015, Table 3](https://arxiv.org/abs/1501.06609). Take the largest score in each sector. Try 12–30 hours too, as well as three averaging widths and four aperture choices. **All 24 variants** place the best event in sector 111 with its recovery centered within 1.5 hours of the other estimates. These are dependent tests of the same data. [Full search table](results/double_search.csv).
4. The central pixel with four-hour averages gives best scores of +1.10%, −1.37%, −0.58% and +2.87% respectively in sectors 6, 33, 87 and 111. The last has 19-hour spacing. The wider grid picks 17 hours with 2.97%. This coarse shape score serves a different purpose from the two-Gaussian timing fits.

### Could chance do this?

For each sector split at gaps of at least two hours. Within each stretch temporarily interpolate shorter holes, append a reversed copy to reduce edge jumps, and randomize Fourier phases while preserving amplitudes and holding the constant and Nyquist terms fixed. Take the first half and restore the gaps. Repeat the central-pixel 18–22 hour search, retaining the best score over **all four sectors** each time. Of 5,000 simulated searches, [2,242 reach or beat the observation](results/double_surrogates.csv). For sector 111 alone it is 1,988.

This test allows the event itself to contribute power to the simulated signals. It assumes a random-phase process within a stretch and changes the distribution of flux values. It illustrates the cost of looking at many dates. It cannot give the probability that the observed pair is real, nor the probability that a particular physical explanation is correct.

### Would earlier data have shown the same pair?

At every usable grid center, subtract two Gaussians from the observed central-pixel series. Use the widths and depths from the published 2008 A, 2008 E and 2011 H examples, or the [2026 quadratic-baseline fit](results/pair.csv). Search within two hours of each injection for a score of at least 2.8%. These trials overlap and use the recorded light curve, including any real events. They assume the specified depths in percent of observed sector flux, with no correction for color or dilution.

| Input double dip | Recovered in 2018–19 | 2020–21 | 2024–25 |
| --- | ---: | ---: | ---: |
| 2008 A | 83% | 44% | 85% |
| 2008 E | 35% | 22% | 24% |
| 2011 H | 0% | 0.1% | 0% |
| 2026 fit | 69% | 24% | 69% |

The 2011 H example has a shallow 1.5% first dip and broad features. The test misses almost all of them. Even a 2026-like pair can hide in the steeper, [strong 2020–21 wave](RHYTHMS.md). A change in the rate of blinking cannot be established by counting visible pairs. [Full and half-depth trials](results/double_injections.csv).

## Reproduce

Use the [README environment](README.md#reproduce). The fitted parameters are already in the repository. To regenerate them first, run `python blink.py`.

```sh
python doublet.py
python doubleplot.py
```

Data from NASA TESS via STScI MAST TESScut, sectors 6, 33, 87 and the available portion of 111. See [credits](README.md#prior-art-and-credits).

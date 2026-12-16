# The CM Draconis orbit misses two parts of sector 26

The [short-pair fit](CMORBIT.md) is incomplete. It predicts events in some earlier data outside those 26 windows. Sectors 24 and 25 favor the forward trajectory. Both parts of sector 26 disfavor it. The same pattern holds in raw and corrected light under all eight baseline choices. These dates were visible during discovery. This is a check of extrapolation from the shorter crossings, with no claim of independent confirmation.

![The two successes and two misses](cmlongplot.png)

In sector 24 the observations start during a predicted dip. The return to normal light agrees well in time with the prediction. In sector 25 a drop is clearly visible close to the predicted time. In sector 26 an apparent flare interrupts the first predicted event and any later dip seems displaced. The flare alone does not explain the entire discrepancy. The portion of the early event nearest the deep stellar eclipse was excluded.

### Test details

For each of the four blocks in the figure I compared a local baseline with the same baseline plus the fixed trajectory and radius. I used a straight line or a quadratic, with either no prior correction or subtraction of the median brightness measured at the same binary phase up to three, six or twelve cycles away. I fitted the trend independently for each hypothesis, using a soft loss function to reduce leverage from flares. The stellar eclipse intervals were excluded from the calculations. Predicted light losses add when both stars are covered, an approximation that is unreliable during a stellar eclipse. I integrated across exposures. Each section of the figure starts and ends at the available times. A few large excursions are outside the vertical scale.

| Visit | Exposure centers with predicted drop above 800 ppm | Range of score gains in raw flux |
|---|---:|---:|
| 24 | 62 | +9.6 to +38.4 |
| 25 | 51 | +25.9 to +52.4 |
| 26 earlier | 162 | −49.7 to −37.8 |
| 26 later | 44 | −23.8 to −10.4 |

Gains are twice the reduction in robust loss. The ranges reflect baseline choice. They are neither uncertainty bars nor independent trials. The reverse solution also fails in sector 26. In the [full table](cmlong.csv), factor is the fitted multiple of the predicted drop if freed and opt_gain is the corresponding improvement. The [individual measurements](cmlong_points.csv) include the six-cycle correction. For plotting I used the residuals with the fixed model and a line.

### Sparse sector 15

The forward prediction also fits the earlier half-hour QLP exposures poorly. The first event has just two samples above the 800 ppm model threshold. All four raw linear-baseline comparisons disfavor that prediction. Three of the four disfavor the second. Exposure averaging alone is already included. The original [fixed-window means](CMWINDOW.md) were slightly positive for this visit. The updated trajectory, especially the first time, and the expected depth make a difference. There is no clean detection here.

### Reproduce

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmdra.py search
    python cmextra.py 15
    python cmlong.py
    python cmlongplot.py

To recreate only the plot, compile the library and run the final command using the shared tables. Based on NASA TESS observations retrieved through MAST.

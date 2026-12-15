# A flash near WD 1927+111

Two brightening sequences passed the [initial screen](EMBER.md) in the light of TIC 134846687, also known as [WD 1927+111](https://simbad.idia.ac.za/simbad/sim-id?Ident=WD+1927%2B111). The strongest single flash belongs to the proposed 6.5914-day sequence. A sharp rise and slower decay suggest a flare.

TIC 134846717, a red dwarf just 12.7 arcseconds away, is about two TESS magnitudes brighter. The two stars have similar parallaxes and motions in the [catalog](flare1927.json). The red dwarf has a [reported rotation period of 9.134 days](https://arxiv.org/pdf/2612.12310#page=14). This gives a second way to check the position of the varying light.

![Twenty-second observations and changes in the two-minute pixel images](flare1927.png)

## Where did the light come from?

The stars are **0.65 detector pixels apart**. In the two-minute target images I subtracted the median scene from 45 to 6 minutes before the flash from the average between −1.8 and +3.5 minutes. In a separate calculation I fitted the 9.134-day variation while accounting for pointing, a slow trend and large excursions. I fitted an elliptical Gaussian to the core of each resulting image. I used the cutout sky projection with approximate proper-motion and pointing corrections.

| Position in the cutout | Column | Row |
|---|---:|---:|
| Catalog white dwarf | 5.49 | 5.55 |
| Catalog red dwarf | 5.64 | 6.18 |
| Extra light during the flash | 5.69 | 6.27 |
| Variation on the red dwarf rotation period | 5.65 | 6.15 |

The flash is about 0.10 pixel from the red dwarf and 0.75 pixel from the white dwarf. Adding differences from 505 other intervals gives an approximate random spread of 0.07–0.08 pixel on either side of each fitted coordinate for the middle 95%. The difference from the red dwarf position is larger than random error alone suggests. This simple fit does not calibrate the shape of the pixel response, blending or sky projection systematics. The red dwarf is the better explanation of the two.

## Is there a clock?

The 6.5914-day sequence has four events. Omitting the strongest leaves a score of 6.54, and omitting the two strongest leaves 2.55. For the six events at 3.9712 days those scores are 6.96 and 4.72. This is a diagnostic of dependence on the largest events. The original predictions remain in the earlier-date test. The flash gives no evidence of a transiting planet.

[Original peaks](flare1927_input.csv) · [Events](flare1927_events.csv) · [Positions](flare1927_centers.csv) · [Pixel values](flare1927_images.csv)

    python flare1927.py
    python flaretrack.py

The first command downloads the two-minute TESS target pixel file for sector 81 and checks its hash. The second downloads the twenty-second light curve for the same dates.

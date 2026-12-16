# What was behind CM Draconis?

CM Draconis moved about 50 arcseconds between 1991 and the TESS observations. This gives us a way to look behind the binary. I see no obvious stationary star bright enough to explain the [paired dips](CMTEST.md) close to the middle of its recent path. In the four Pan-STARRS bands, adding a hypothetical magnitude 17.66 star at any of 804 positions in the central circle produces a larger local excess than any measured there. The bands differ from TESS, so this comparison depends on color.

![Archival images showing the location of CM Dra and the later track](cmback.png)

The left panel is a red photographic plate from 1991. The right panel is an i-band stack of exposures taken years before TESS. The dark patch at the bright star is missing data in the stack. All the central test apertures have finite pixels. I used the red plate for visual context only. The quantitative test uses the four digital stacks.

## How bright would a contaminant have to be?

If a background star supplies all of a 0.1% drop by disappearing completely, it must ordinarily supply at least 0.1% of the light in the aperture. The [sector 16 TESS file](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0016/0000/0001/9957/4208/tess2019253231442-s0016-0000000199574208-0152-s_tp.fits) gives T magnitude 10.1645 for CM Dra. With equal throughput and negligible other light this implies a contaminant of about T = 17.66 or brighter. Partial eclipses require more flux.

I used the [Pan-STARRS image service](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812251/PS1%2BImage%2BCutout%2BService) and the [stack calibration](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812339/PS1%2BStack%2BImages). For each position on a quarter-arcsecond grid, sum within 1.5 arcseconds and subtract the local median from an annulus at 2 to 3.2 arcseconds. Test the region within 4 arcseconds of the 2022.8 position and a larger region within 4 arcseconds of the entire 2019.70–2024.95 path. These radii define search regions, not positional confidence limits.

| Band | Brightest measured aperture in circle | Injection threshold in circle | Injection threshold along entire path |
|---|---:|---:|---:|
| r | 23.00 | 21.62 | 20.71 |
| i | 20.91 | 20.47 | 18.48 |
| z | 20.72 | 20.02 | 19.18 |
| y | 19.72 | 18.35 | 17.58 |

Numbers are approximate magnitudes in the respective bands. Lower means brighter. Injections **brighter than the threshold** exceed the largest observed excess everywhere on that sampled grid, for the adopted 1.8 arcsecond circular Gaussian. This follows by bounding the increase in the annulus median by the largest added annulus value. I also explicitly injected a magnitude 17.6645 source in each band. In the larger region it beat the largest excess at all 1,895 positions in r, i and z, and all but four in y. The overlapping positions are highly correlated.

The nearest [catalog entries](cmbackcat.csv) with multiple detections are 7.2, 9.7 and 6.9 arcseconds from the estimated positions in 2019.73, 2022.8 and 2024.53. Catalog completeness is uncertain around bright, fast-moving stars. A different light profile, color, transient source, source moving with the binary or contaminant outside the grid could evade these checks. No part of this test distinguishes stellar activity from a planet.

[Photometry and injection checks](cmbacksky.csv) · [Archive URLs and checksums](cmbackfiles.csv) · [Motion of the dimming in TESS images](CMROUTE.md)

    python cmbacksky.py
    python cmbackplot.py

The first command retrieves the public images and catalog entries. The second overlays the [Gaia motion](cmfield4.csv). The plate came from the Caltech Oschin Schmidt Telescope and the Second Palomar Observatory Sky Survey, supported by NSF, National Geographic, the Sloan and Samuel Oschin foundations and Eastman Kodak. STScI digitized the survey under NAG W-2166. See the [DSS credits](https://archive.stsci.edu/dss/acknowledging.html). The digital stacks and catalog are from the [Pan-STARRS1 Surveys and contributors](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812487/PS1%2BIndividual%2BAcknowledgements) via STScI and MAST.

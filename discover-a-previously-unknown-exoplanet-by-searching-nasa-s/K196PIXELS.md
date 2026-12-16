# Kepler-196 has a shallow dip in the central pixels

The [22.916-day signal](DAYPAIRS.md) remains visible in multiple apertures in the thirteen available quarters. The mean in the official aperture is about **82 parts per million** in each of the two groups of quarters. The original search narrowly missed its threshold. This pixel study uses the same dates and cannot change that decision.

## What disappears at the predicted time?

I used the [original target pixel files](k196files.csv). In each window I fitted a line and a box integrated over the long exposure to every pixel. All pixels used the same weights, downweighting large residuals in the standard aperture. I excluded known transits when inspecting the extra dip. For a comparison planet I excluded the other known clocks and the proposed one. The core contains collected pixels with centers no more than 1.25 pixels from the target. Across quarters that gives four or five pixels.

| Clock | Standard aperture | Core | Whole stamp | Outside standard aperture |
|---|---:|---:|---:|---:|
| Kepler-196 b | 543 | 549 | 579 | 95 |
| Kepler-196 c | 721 | 734 | 710 | 69 |
| Kepler-196 d | 684 | 701 | 673 | 70 |
| Trial, all 42 windows | 82 | 68 | 67 | −6 |
| Trial, 28 training windows | 82 | 77 | 69 | −5 |
| Trial, 14 comparison windows | 83 | 47 | 65 | −10 |

Values are ppm of the light in each aperture, except the last column uses the whole stamp as denominator. Summaries use weights based on the precision in the standard aperture. The window coverage and fit rules differ slightly from the [direct light-curve study](DAYPAIRS.md). Odd and even cycles give 70 and 97 ppm in the standard aperture. Omitting any one quarter gives 77 to 89 ppm.

The position of the missing light is imprecise. A direct sum of signed pixel deficits times position, divided by the total deficit, puts it 2.1 arcseconds west and 3.2 south of the median image center. The noise in these sums on 82 shifted schedules corresponds to roughly 2.8 and 8.9 arcseconds respectively at this depth. These scales ignore denominator uncertainty. This does not distinguish the star from a close neighbor. The shifts were made at multiples of one eighty-third of the period with the original window masked. The comparisons do not account for the full search.

[Per-quarter apertures](k196detector.csv) · [Individual events and shifts](k196pixels.csv)

    python k196where.py

For a fresh download from NASA Kepler via MAST, run the following first.

    python k196fetch.py
    python k196pixels.py

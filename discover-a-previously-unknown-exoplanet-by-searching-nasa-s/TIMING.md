# Can the shorter signal explain the longer one's timing?

The [TOI-4298 field](UPDATE.md) contains a short sequence around 9.995 days and a previously reported longer sequence near 28.896 days. A gravitational interaction big enough to reproduce the longer sequence's timing changes could support a common host. I tested a limited family of such models.

## What the measurements require

I fitted [five isolated long events](longtimings.csv) with a shared trapezoid and individual time shifts. The sixth overlaps a short event and is omitted. After subtracting the best line in cycle number, the range of timing residuals is **186–196 minutes** across raw and corrected photometry, two window lengths and linear and quadratic baselines. The default corrected fit gives +82, −111, +18, +1 and +9 minutes. The first two historical events dominate this result. Circularly shifting residuals within windows and refitting a fixed template gives a central 90% range of 165–222 minutes for the default fit. These resamples assume the fitted offsets are real and estimate sensitivity to noise.

## A gravitational check

I integrated coplanar, exactly edge-on Newtonian orbits around an assumed 1.14 solar mass star, initializing each orbit using the observed period and conjunction. The model includes the indirect acceleration from motion of the star. I located crossings in front of the star and iterated the initial periods and phases to remove linear drift. I measured the same five long cycles in each integration.

| Inner mass in Earth masses | Outer mass | Initial eccentricity of both | Modeled timing range in minutes |
|---:|---:|---:|---:|
| 10 | 10 | 0 | 0.06 |
| 30 | 10 | 0 | 0.18 |
| 300 | 10 | 0 | 2.03 |
| 10 | 10 | 0.10 | 1.15–7.28 |
| 10 | 10 | 0.20 | 5.64–29.77 |
| 30 | 10 | 0.10 | 3.44–21.89 |
| 30 | 10 | 0.20 | 17.07–92.93 |

See [all 70 runs](timing_models.csv), including a zero-mass numerical check with residual ranges under 0.001 minute. The eccentric cases use four orientations of each orbit at quarter-turn intervals. Angles in the file are radians from the sky-plane axis. The largest simulated range is less than half the smallest observed range.

The tested interactions cannot account for the timing changes. Other masses, orbital geometries, an additional companion, changes in event shape, a misidentified event or separate hosts remain possible. The integrations span the observations only. They neither measure masses nor establish long-term stability.

```sh
python products.py lead.txt
python timing_offsets.py
python dynamics.py
```

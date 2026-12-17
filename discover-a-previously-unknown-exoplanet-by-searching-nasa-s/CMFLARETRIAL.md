# Can a flare explain the missed CM Draconis crossing?

**Sector 26 remains unresolved.** The original predictions fit poorly. Giving both competing explanations the freedom to include stellar flares makes the sector inconclusive. This analysis was chosen after seeing the failure. It cannot establish that there was a flare or a transit.

I kept the six gravitational solutions fitted [without the problem visit](CMELLIPTIC.md), the [noise covariance](CMNOISE.md), both observation intervals and aperture data. Each hypothesis fits a local line and allows one positive pulse per interval. I scanned peaks every three minutes, Gaussian rise scales of 2, 8, 20 or 40 minutes and exponential decay times of 6, 15, 30, 60 or 120 minutes, with rise no longer than decay. I optimized a nonnegative amplitude separately for each alternative. This is a flexible approximation. There is no penalty for an improbable pulse or a coincidence with a transit.

The gain is the decrease in covariance-weighted squared residuals from including the fixed planet. Positive values favor including it. The first column reproduces the earlier estimates to within 1e-9. I also put each expected signal into 17 other intervals at the same binary phase and ran the same comparison.

| Orbit | Original gain | With pulses | Positive after injection | Median gain after injection |
|---|---:|---:|---:|---:|
| KY low | −30.1 | +0.8 | 16/17 | 13.85 |
| KY shape | −26.4 | +3.1 | 16/17 | 13.37 |
| Martin low | −32.9 | −0.3 | 17/17 | 14.93 |
| Martin shape | −35.1 | −1.8 | 17/17 | 15.66 |
| Morales low | −31.1 | +1.4 | 16/17 | 13.39 |
| Morales shape | −30.8 | +2.3 | 17/17 | 14.24 |

For each trajectory just one of 17 unmodified comparison dates gave a positive gain. The real result fell between typical controls and typical insertions. In five of six models the second interval still disfavors the transit. These tests share dates and do not yield a probability of a planet.

With the original early forward fit from [the comparison](CMRACE.md), 13 of 14 intervals in the seven later visits still favor the predicted crossings, with a total gain of 164.39. Sector 56 retains two positive gains totaling 18.53. Sector 86 now has one of two positive and a total of −4.97. These are reanalyses of TESS observations.

Use the working directory and dependencies of [the noise test](CMNOISE.md). Run `python cmflaretrial.py`. For each model sum the two parts at shift zero. The injected column applies to the other dates only for the insertion comparison.

[Code](cmflaretrial.py) · [All outcomes](cmflaretrial.csv)

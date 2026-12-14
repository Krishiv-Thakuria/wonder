"""Check for repeated waves outside predicted dips on strongly repeating stars."""

from measure import load
import numpy as np
from astropy.timeseries import LombScargle

for k, p, e, d in [
    ("166713554", 7.040403628, 4208.158872, 0.252),
    ("65324756", 4.523861518, 4207.524608, 0.204),
    ("241528192", 1.355687263, 4046.385381, 0.06),
]:
    a = load(k)
    t = a[:, 0]
    y = a[:, 2]
    i = abs((t - e + p / 2) % p - p / 2) > 0.8 * d
    ls = LombScargle(t[i], y[i])
    freq, power = ls.autopower(
        minimum_frequency=0.25, maximum_frequency=65, samples_per_peak=10
    )
    f = freq[np.argmax(power)]
    mid = abs((t - e + p / 2) % p - p / 2) < d / 2
    m = ls.model(t, f)
    print(
        k,
        "cycles per proposed orbit",
        round(f * p, 4),
        "dip, wave, residual ppm",
        np.round([-y[mid].mean(), -m[mid].mean(), (m - y)[mid].mean()], 1),
    )
    model = np.zeros(len(t))
    frequencies = []
    for step in range(6):
        trial = LombScargle(t[i], (y - model)[i])
        g = freq[np.argmax(trial.power(freq))]
        model += trial.model(t, g)
        frequencies.append(round(float(g * p), 3))
    print(
        "six frequencies in orbital units",
        frequencies,
        "residual ppm",
        round((model - y)[mid].mean(), 1),
    )

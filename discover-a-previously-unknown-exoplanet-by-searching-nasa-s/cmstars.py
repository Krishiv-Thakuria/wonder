"""Three published stellar geometries. Hold the common eclipse clock fixed."""

from cmshape import np, rad, ab, inc
from cmgeometry import ep, pb
from astropy.constants import R_sun, au
from scipy.optimize import brentq


class Binary:
    def __init__(self, name, length, radii, angle, ecc, omega, mass):
        self.name = name
        self.ab = length
        self.rad = np.array(radii)
        self.inc = np.deg2rad(angle)
        self.ecc = ecc
        self.omega = np.deg2rad(omega)
        self.ratio = np.array(mass)[::-1] / sum(mass)
        E = 2 * np.arctan(
            np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(0.5 * (np.pi / 2 - self.omega))
        )
        self.M0 = E - ecc * np.sin(E)
        self.secondary = brentq(lambda x: self.pair(ep + x)[0], 0.43 * pb, 0.57 * pb)

    def pair(self, t):
        M = 2 * np.pi * (t - ep) / pb + self.M0
        E = M
        for i in range(5):
            E = M + self.ecc * np.sin(E)
        a = np.cos(E) - self.ecc
        b = np.sqrt(1 - self.ecc**2) * np.sin(E)
        return -np.cos(self.omega) * a + np.sin(self.omega) * b, np.sin(
            self.omega
        ) * a + np.cos(self.omega) * b


solar = (au / R_sun).value
stars = [
    Binary("KY", ab, rad, np.rad2deg(inc), 0.0038, 119, [0.2307, 0.2136]),
    Binary(
        "Martin",
        0.0173945 * solar,
        [0.25113, 0.23732],
        89.5514,
        0.00527,
        107.98,
        [0.22507, 0.21017],
    ),
    Binary(
        "Morales",
        0.01752 * solar,
        [0.2534, 0.2396],
        89.769,
        0.0054,
        107.6,
        [0.231, 0.2141],
    ),
]

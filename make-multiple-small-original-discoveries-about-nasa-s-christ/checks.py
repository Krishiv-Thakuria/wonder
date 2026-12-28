"""Stress tests on TESS events. All windows were picked after inspection."""
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import maximum_filter
from common import tess
from blink import WINDOWS, contrast, write_csv


def check(cube, event):
    t, a, r, x, y, w, sky = cube
    label, sec, c, l, h, half = event
    j, i = round(y), round(x)
    delta, ref, sets = contrast(t, a, c, l, h, half)
    gy, gx = np.gradient(ref)
    yy, xx = np.indices(delta.shape)
    # A first-order model for common gain, translation, and changing planar background.
    # Exclude the target and use soft L1 loss to reduce leverage from other variables.
    predictors = np.stack([np.ones_like(xx), xx-x, yy-y, ref, gx, gy], axis=-1)
    mask = r > 2.0
    X = predictors[mask]
    b = least_squares(lambda b: X @ b - delta[mask], np.zeros(6),
                      loss="soft_l1", f_scale=.5, x_scale="jac").x
    residual = delta - predictors @ b
    # Split interleaved cadences. This tests single bad points, not correlated noise.
    core = a[:,j,i]
    split = [contrast(t[k::2], core[k::2], c, l, h, half)[0] for k in (0,1)]
    # Shift both reference windows and vary the width, excluding poorly sampled cases.
    trials = []
    for wscale in [.7,1.0,1.3]:
        for a1 in [-.05,0,.05]:
            for a2 in [-.05,0,.05]:
                try:
                    loss, base, _ = contrast(t, core, c, l+a1, h+a2, half*wscale)
                except AssertionError:
                    continue
                trials.append(100*loss/base)
    # The brightest unrelated peaks on the same stamp are useful pointing controls.
    peaks = (ref == maximum_filter(ref, size=3)) & (r>2.5) & (ref > 40)
    peers = 100 * delta[peaks]/ref[peaks]
    return dict(event=label, original_loss=delta[j,i], after_regression=residual[j,i],
                even_loss=split[0], odd_loss=split[1], n_versions=len(trials),
                min_pct=min(trials), max_pct=max(trials), n_peaks=len(peers),
                max_peer_loss_pct=max(peers,default=np.nan),
                median_peer_loss_pct=np.median(peers) if len(peers) else np.nan)


if __name__ == "__main__":
    checks = []
    for n, windows in WINDOWS.items():
        for s in sorted(set(z[1] for z in windows)):
            cube = tess(n,s)
            for e in windows:
                if e[1] == s:
                    checks.append(dict(Mon=n, **check(cube,e)))
    print(write_csv(checks,"stress").round(3).to_string(index=False))

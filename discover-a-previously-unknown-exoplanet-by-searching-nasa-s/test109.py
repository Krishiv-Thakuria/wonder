"""Check the binary period search against a direct, small NumPy reconstruction."""

from scan109 import np, tick, search, contrast

rng = np.random.default_rng(109037)
a = rng.normal(size=(6, 6131))
a[:, 301:747] = 0
a[:, 2009:2689] = 0
a[:, 4326:4808] = 0
a[0, 27::131] += 3.0
a[2, 73::179] -= 4.0
g = np.array(
    [[131, 0], [179, 2], [168.2, 1], [90.268149, 3], [510.01, 4], [518.0097, 5]]
)
result = search(a, g * [tick, 1])
for i, (p, j) in enumerate(g):
    # Reconstruct the rounded starts from the exact float passed through the protocol.
    p = p * tick / tick
    starts = np.floor(np.arange(0, len(a[0]) / p + 1) * p + 0.5).astype(int)
    profiles = np.arange(int(np.ceil(p)))[:, None] + starts[None, :]
    padded = np.r_[a[int(j)].astype("f4"), 0.0]
    vals = padded[profiles.clip(max=len(padded) - 1)]
    n = np.count_nonzero(vals, 1)
    score = vals.sum(1) / np.sqrt(np.maximum(n, 1))
    for sign, col in [(1, 0), (-1, 3)]:
        stat = np.where(n >= 8, sign * score, 0)
        best = np.argmax(stat)
        assert stat[best] > 0
        np.testing.assert_allclose(
            result[i, col : col + 3], [stat[best], best, n[best]], rtol=2e-5, atol=2e-5
        )
assert result[0, 1] == 27 and result[1, 4] == 73
t = np.arange(0.0, 3.0, 1 / 720)
t = t[(t < 1.401) | (t > 1.42)]
v = t[:, None] * np.array([[80.0, -30.0]]) + 1
v[abs(t - 1.5) < 0.044] -= np.array([[210.0, 180.0]])
z, ok = contrast(t, v, np.array([1.5]), 0.086)
assert ok.all()
np.testing.assert_allclose(z, [[210.0, 180.0]], atol=0.0001)
print("6 periods of both signs, event counts and two sloping baselines passed.")

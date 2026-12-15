"""Check pair enumeration against brute force on a synthetic interrupted time series."""

from skipcycles import day, length, solve, seeds, pull, np


def main():
    rng = np.random.default_rng(2369755)
    z = np.zeros((length, 2), dtype="f4")
    p = day * 89 + 45
    l = day * 460 + 7
    for cycle in (0, 2, 5, 8, 14, 17, 21, 25):
        k = l + cycle * p
        x = np.arange(-60, 62)
        common = rng.normal(0, 0.4, len(x))
        z[k + x] = common[:, None] + rng.normal(0, 0.2, (len(x), 2))
        z[k] = [4.1, 4.3]
        z[k + 31] = [-3.5, -3.2]
    # A covered miss exactly on the putative orbit, and several unrelated dips.
    z[l + 30 * p] = [-0.5, 0.4]
    z[l + 2000] = [3.0, 4.2]
    z[l + 9400] = [3.5, 3.6]
    d = 0.16
    out, up, down = solve(z, d, 0.0756)
    brute = []
    for sign in [1, -1]:
        peaks = seeds(z, sign, d).astype(int)
        for i, q in enumerate(peaks):
            for a in peaks[:i]:
                for h in range(1, 1 + int((q - a) / (day * 25))):
                    period = (q - a) / day / h
                    if not 25 <= period <= 300:
                        continue
                    idx = pull(z, a, q, h)
                    vals = z[idx].astype(float) * sign
                    both = int(sum(vals.min(axis=1) > 0))
                    if both < 3:
                        continue
                    n = len(vals)
                    s = vals.sum(0) / np.sqrt(n)
                    score = min(vals.sum(0) - vals.max(0)) / np.sqrt(n - 1)
                    brute.append([sign, a, q, h, n, both, s[0], s[1], score])
    np.testing.assert_allclose(out, brute, rtol=0, atol=1.0e-10)
    win = out[out[:, 8].argmax()]
    assert (win[2] - win[1]) / win[3] == p and win[4] == 9 and win[5] == 8, win
    print(
        len(out),
        "rows agree. Injected period",
        (win[2] - win[1]) / win[3] / day,
        "covered miss retained",
    )


if __name__ == "__main__":
    main()

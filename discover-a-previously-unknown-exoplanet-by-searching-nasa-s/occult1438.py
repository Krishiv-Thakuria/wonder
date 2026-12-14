"""Look for secondary eclipses, duration changes and odd-even mismatch on direct pixels."""

from direct1438 import names, np, write
from rv1438 import P, E
from pathlib import Path


def scores(y, w, templates):
    return -np.sum(templates * w * y, axis=1), np.sum(w * templates**2, axis=1)


def process(f):
    t, y, s = np.load(f).T
    cycle = np.rint((t - E) / P)
    phase = (t - E) / P - cycle
    w = 1 / s**2
    x = phase * P
    q = np.clip((0.042 - abs(x)) / 0.009, 0, 1)
    u = abs(x) > 0.16
    # Circular cross-correlation on four-minute phase bins after masking primary.
    m = 900
    j = np.rint((phase[u] % 1) * m).astype(int) % m
    flux = np.bincount(j, weights=-y[u] * w[u], minlength=m)
    weight = np.bincount(j, weights=w[u], minlength=m)
    z = np.arange(m) / m
    h = np.clip((0.042 - np.minimum(z, 1 - z) * P) / 0.009, 0, 1)

    def corr(a, b):
        return np.fft.irfft(np.conj(np.fft.rfft(a)) * np.fft.rfft(b), n=m)

    return np.array([corr(h, flux), corr(h * h, weight)]), np.array(
        scores(
            y,
            w,
            np.array(
                [
                    q,
                    q * (cycle % 2 == 0),
                    q * (cycle % 2 == 1),
                    q * (x < 0),
                    q * (x >= 0),
                ]
            ),
        )
    )


def main():
    fs = sorted(names())
    data = [process(Path("ap" + f.split("-")[1] + ".npy")) for f in fs]
    a, b = [np.array(v) for v in zip(*data)]
    rng = np.random.default_rng(609)
    weights = rng.multinomial(len(fs), np.ones(len(fs)) / len(fs), size=5000)

    def summarize(b):
        n, d = b.sum(0)
        sims = weights @ b[:, 0] / (weights @ b[:, 1])
        return n / d, sims.std(0), sims

    dep, sd, draw = summarize(b)
    for j, name in enumerate(["total", "even", "odd", "early half", "late half"]):
        print(name, round(dep[j], 2), round(sd[j], 2))
    for i in [1, 3]:
        print(
            "difference",
            round(dep[i] - dep[i + 1], 2),
            round((draw[:, i] - draw[:, i + 1]).std(), 2),
        )
    cols = np.arange(90, 811)
    c = a[:, :, cols]
    dep, sd, draw = summarize(c)
    j = np.where(cols == 450)[0][0]
    print("opposite", dep[j], sd[j])
    # Use sector-level sign randomization for the largest secondary anywhere.
    stat = dep * np.sqrt(c[:, 1].sum(axis=0))
    j = stat.argmax()
    phases = cols / 900
    print("best phase depth sd score", phases[j], dep[j], sd[j], stat[j])
    count = 0
    for _ in range(40):
        signs = rng.choice([-1, 1], size=(500, len(fs)))
        null = (signs @ c[:, 0]) / np.sqrt(c[:, 1].sum(0))
        count += sum(null.max(1) >= stat[j])
    print("sign flips >= peak", count, 20000)
    write(
        "occult1438.csv",
        [
            dict(phase=p, depth=d, sd=e, stat=q)
            for p, d, e, q in zip(phases, dep, sd, stat)
        ],
    )


if __name__ == "__main__":
    main()

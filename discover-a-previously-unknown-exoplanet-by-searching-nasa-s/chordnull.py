"""Sector wild bootstrap for a provisional transit-duration trend."""

import sys
import time

from chordmodel import Events, np, sample, write


def run(i, count):
    t = Events(sample("phot"), i, 1)
    null, a = t.fit(True, True)
    m = t.project(t.shape(a)[0])
    r = t.obs - m
    generator = np.random.default_rng(350000 + i)
    out = []
    now = time.time()
    for j in range(count + 1):
        sign = (
            generator.choice([-1.0, 1.0], size=len(t.sectors))
            if j
            else np.ones(len(t.sectors))
        )
        t.obs = m + r * sign[t.h]
        q, _ = t.fit(True, True, False)
        alt, _ = t.fit(True, False, False)
        out.append(
            dict(
                draw=j,
                delta=q["cost"] - alt["cost"],
                rate=alt["rate_syr"],
                bdot=alt["bdot"],
                bound=alt["active"],
                null_bound=q["active"],
            )
        )
        if j % 25 == 0 or j == count:
            count_ge = sum(x["delta"] >= out[0]["delta"] for x in out)
            print(
                i,
                j,
                round(out[0]["delta"], 3),
                count_ge,
                round(count_ge / len(out), 5),
                round(time.time() - now, 2),
                flush=True,
            )
            write(f"chordnull{i}.csv", out)


if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]))

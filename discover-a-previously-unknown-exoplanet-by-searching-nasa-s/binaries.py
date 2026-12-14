"""Check harmonics in the Villanova public Kepler eclipsing binary catalog."""

from pathlib import Path
import requests, re


def get():
    url = "https://keplerebs.villanova.edu/"
    with requests.Session() as s:
        html = s.get(url, timeout=30).text
        csrf = re.search(
            r"""name=['"]csrfmiddlewaretoken['"] value=['"]([^'"]+)""", html
        ).group(1)
        r = s.post(
            url,
            data={"csrfmiddlewaretoken": csrf, "format": "file_csv"},
            headers={"Referer": url},
            timeout=50,
        )
        r.raise_for_status()
        if "<html" in r.text[:500].lower():
            raise ValueError("unexpected HTML")
        Path("binaries.csv").write_bytes(r.content)


if __name__ == "__main__":
    get()
if __name__ == "__main__":
    import numpy as np

    z = np.loadtxt("binaries.csv", delimiter=",", usecols=[0, 1, 3])
    print("catalog size", len(z))
    for p, e in [
        (3.14586774, 860.241699),
        (4.0901766042, 859.327351),
        (41.012986, 876.06727),
    ]:
        for m in [0.25, 1 / 3, 0.5, 1, 2, 3, 4]:
            for k, per, bjd in z[abs(z[:, 1] / (m * p) - 1) * 1450 < 0.25]:
                cycle = min(per, p)
                print(
                    p,
                    m,
                    int(k),
                    per,
                    "drift h",
                    round(abs(per / (m * p) - 1) * 1450 * 24, 3),
                    "distance from primary/half h",
                    [
                        round(
                            float(
                                abs(
                                    (bjd - 54833 - e + shift * per + cycle / 2) % cycle
                                    - cycle / 2
                                )
                                * 24
                            ),
                            3,
                        )
                        for shift in [0, 0.5]
                    ],
                )

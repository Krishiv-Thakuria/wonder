import requests, time


def psmean():
    for k, x, y in [("1438", 280.920025, 74.93392), ("6257", 293.32507, 76.920147)]:
        time.sleep(5)
        cols = ["objID", "raMean", "decMean", "nDetections"] + [
            b + n
            for b in "grizy"
            for n in ["MeanPSFMag", "MeanPSFMagErr", "MeanPSFMagNpt"]
        ]
        r = requests.get(
            "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
            params=dict(
                ra=x, dec=y, radius=1.4 / 3600, columns="[" + ",".join(cols) + "]"
            ),
            timeout=75,
        )
        print(k, r.status_code, r.text[:740])
        if r.ok and "raMean" in r.text[:80]:
            open("psmean" + k + ".csv", "wb").write(r.content)


if __name__ == "__main__":
    psmean()

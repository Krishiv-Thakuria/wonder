"""Time coverage in archival ground photometry of CM Dra, Morales et al. 2009."""

from cmnext import (
    fits,
    depth,
    pb,
    ep,
    np,
    write,
    u,
    SkyCoord,
    get_body_barycentric,
    Time,
    c,
    e,
    p,
)
import hashlib, requests
from pathlib import Path

digests = [
    "e8e6a2bc0282fc8fa341067ef2f680be200381fe1065c9cad9ae3b5cc9fb12a5",
    "3b8d30fb86169e8f6bf48b6b46315ef4791b7636c99ef95b48af5322f1913f32",
]


def data(use_flux=False):
    for i, h in enumerate(digests, 1):
        f = Path(f"apj294891t{i}_mrt.txt")
        if not f.exists():
            url = (
                "https://content.cld.iop.org/journals/0004-637X/691/2/1400/revision1/"
                + f.name
            )
            r = requests.get(url, timeout=100)
            r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest() == h
            f.write_bytes(r.content)
        assert hashlib.sha256(f.read_bytes()).hexdigest() == h
        hj = np.loadtxt(f, usecols=0)
        assert len(hj) == [11364, 8302][i - 1]
        if i == 1:
            cut = np.argmin(np.diff(hj)) + 1
            assert cut == 5705 and abs(hj[cut] - 2450172.99780) < 1e-5
            blocks = [("FCAPT_R", slice(None, cut)), ("FCAPT_I", slice(cut, None))]
        else:
            blocks = [("Sleuth_r", slice(None))]
        flux = np.loadtxt(f, usecols=1) if use_flux else None
        # Convert published HJED (TT) to barycentric TDB. Correction for Sun's
        # displacement is small. Evaluate it at the tabulated heliocentric time.
        clock = Time(hj, format="jd", scale="tt").tdb
        unit = SkyCoord(248.585, 57.163, unit="deg").cartesian.xyz.value
        dt = (unit @ get_body_barycentric("sun", clock).xyz / c).to_value(u.day)
        t = clock.jd - 2457000 + dt
        for band, sel in blocks:
            yield band, t[sel], flux[sel] if use_flux else None


def usable(t):
    return abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.065


def run():
    obs = list(data())
    results = []
    overlap = []
    for tag, r in fits():
        t = np.concatenate([a for _, a, _ in obs])
        z = depth(t, r, h=0.025).sum(0)
        check = depth(t, r, h=0.0125).sum(0)
        k = 0
        for band, t, _ in obs:
            h = check[k : k + len(t)]
            err = max(abs(h - z[k : k + len(t)]))
            k += len(t)
            ok = usable(t)
            sel = ok & (h >= 500)
            cycles = np.rint((t - e) / p).astype(int)
            nside = 0
            for index in np.unique(cycles[sel]):
                j = sel & (cycles == index)
                center = (max(t[j]) + min(t[j])) / 2
                side = ok & (abs(t - center) < 0.155) & (h < 10)
                left = (side & (t < min(t[j]))).sum()
                right = (side & (t > max(t[j]))).sum()
                if left >= 5 and right >= 5 and j.sum() >= 4:
                    nside += 1
                overlap.append(
                    dict(
                        fit=tag,
                        band=band,
                        cycle=index,
                        first=min(t[j]),
                        last=max(t[j]),
                        n=j.sum(),
                        left=left,
                        right=right,
                        ppm=np.mean(h[j]),
                    )
                )
            results.append(
                dict(
                    fit=tag,
                    band=band,
                    total=len(t),
                    usable=ok.sum(),
                    in500=sel.sum(),
                    cycles=len(set(cycles[sel])),
                    two_sides=nside,
                    ppm_error=err,
                )
            )
        print(
            tag,
            [
                (q["in500"], q["cycles"], q["two_sides"], round(q["ppm_error"], 2))
                for q in results[-3:]
            ],
            flush=True,
        )
    write("cmhistory.csv", results)
    if overlap:
        write("cmhistorytimes.csv", overlap)


if __name__ == "__main__":
    run()

"""Direct measurements on the Gaia DR4 image samples, with no PhotPipe flags."""

from pathlib import Path
import sys
from astropy.table import Table
from dr4photo import sources, time, requests, sha256, np, clean, write
from beatlist import read


def images(star):
    f = Path(star + "EPOCH_IMAGE.xml")
    if not f.exists():
        time.sleep(9)
        r = requests.get(
            "https://gea.esac.esa.int/data-server/data",
            params=dict(
                RETRIEVAL_TYPE="EPOCH_IMAGE",
                ID=sources[star],
                RELEASE="Gaia DR4",
                DATA_STRUCTURE="DATAMODEL_STANDARD",
                FORMAT="votable",
            ),
            timeout=240,
        )
        r.raise_for_status()
        assert b"<VOTABLE" in r.content
        f.write_bytes(r.content)
    b = f.read_bytes()
    assert any(
        b'name="source_id"' in t and f'value="{sources[star]}"'.encode() in t
        for t in b.splitlines()
    )
    return Table.read(f, format="votable"), sha256(b).hexdigest()


def extract():
    rows = []
    meta = []
    for k, sid in sources.items():
        a, h = images(k)
        meta.append(
            dict(
                star=k,
                source_id=sid,
                sha256=h,
                n=len(a),
                num_samples=len(a[0]["af19_samples"]),
            )
        )
        for r in a:
            raw = clean(r["af19_samples"])
            cursor = 0
            for i in range(1, 9):
                x, y = int(r["n_samp_al"][i]), int(r["n_samp_ac"][i])
                assert x * y > 0 and cursor + x * y <= len(raw), (
                    k,
                    i,
                    cursor,
                    x,
                    y,
                    len(raw),
                )
                data = raw[cursor : cursor + x * y].reshape(x, y)
                cursor += x * y
                if i == 1:
                    continue
                assert (x, y) in [(12, 1), (18, 12)]
                # Sum the 2D window across scan, giving the same type of
                # along-scan profile as a faint one-dimensional window.
                u = data.sum(axis=1)
                rows.append(
                    dict(
                        star=k,
                        transit_id=int(r["transit_id"]),
                        ccd_row=int(r["ccd_row"]),
                        af=i,
                        gate=int(r["gates"][i]),
                        angle=clean(r["scan_pos_angle"])[i],
                        n=x,
                        **{f"p{j}": u[j] if j < x else np.nan for j in range(18)},
                    )
                )
        print(k, len(a), flush=True)
    write("dr4pixels.csv", rows)
    write("dr4imagefiles.csv", meta)


def score():
    phot = {(r["star"], r["transit_id"]): r for r in read("dr4ccdtest.csv")}
    pixels = read("dr4pixels.csv")
    out = []
    for k in sources:
        a = [r for r in pixels if r["star"] == k]
        n = int(a[0]["n"])
        t = np.array([r["transit_id"] for r in a]).reshape(-1, 7)
        assert np.all(t == t[:, 0:1])
        keys = [(k, j) for j in t[:, 0]]
        use = np.array([v in phot for v in keys])
        event = np.array([v in phot and phot[v]["event"] == "1" for v in keys])
        rows = np.array([int(r["ccd_row"]) for r in a]).reshape(-1, 7)[:, 0]
        x = np.array([[float(r[f"p{j}"]) for j in range(n)] for r in a]).reshape(
            -1, 7, n
        )
        gate = np.array([int(r["gate"]) for r in a]).reshape(-1, 7)
        assert np.all(
            np.array([int(r["af"]) for r in a]).reshape(-1, 7) == np.arange(2, 9)
        )
        rawdepth = []
        baseline = use & ~event
        # The central six (or ten) samples compared to the edges. A second
        # extraction uses a narrower aperture and three pixels per edge.
        for half, edge in ((3, 2), (2, 3)):
            if n > 12:
                half += 2
            outer = np.concatenate([x[:, :, :edge], x[:, :, -edge:]], axis=-1)
            y = x[:, :, n // 2 - half : n // 2 + half].sum(
                axis=-1
            ) - 2 * half * outer.mean(axis=-1)
            z = np.full(y.shape, np.nan)
            for j in range(7):
                for g in np.unique(gate[:, j]):
                    match = gate[:, j] == g
                    ok = match & baseline & np.isfinite(y[:, j])
                    if ok.sum() < 4:
                        continue
                    ref = np.median(y[ok, j])
                    if ref > 0:
                        z[match, j] = y[match, j] / ref
            enough = np.isfinite(z).sum(axis=1) >= 4
            w = np.full(len(z), np.nan)
            w[enough] = np.nanmedian(z[enough], axis=1)
            y0 = np.nanmedian(w[baseline])
            depth = (1 - w / y0) * 100
            scatter = np.nanmedian(abs(depth[baseline])) * 1.4826
            rawdepth.append((depth, scatter))
        print(
            k,
            sum(use),
            len(keys),
            "visits",
            sum(use & np.isfinite(rawdepth[0][0])),
            "usable",
        )
        for i, key in enumerate(keys):
            v = phot.get(key)
            row = dict(
                star=k,
                transit_id=key[1],
                ccd_row=rows[i],
                has_flux=int(use[i]),
                event=int(event[i]),
            )
            for j, (d, s) in enumerate(rawdepth):
                row.update(
                    {
                        f"depth{j}": d[i],
                        f"mad{j}": s,
                        f"rank{j}": sum(use & (d >= d[i])) if np.isfinite(d[i]) else 0,
                    }
                )
            out.append(row)
            if event[i]:
                print(
                    k,
                    round(float(v["dx_h"]), 2),
                    *(round(row[q], 2) for q in ["depth0", "depth1", "mad0", "mad1"]),
                    row["rank0"],
                    row["rank1"],
                )
    write("dr4imagestest.csv", out)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        extract()
    else:
        score()

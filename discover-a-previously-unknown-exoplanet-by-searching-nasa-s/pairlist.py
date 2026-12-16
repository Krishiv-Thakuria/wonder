"""Pick bright detached pairs from the public Prsa et al. TESS-EBs archive."""

from compact109 import (
    Path,
    base,
    collect,
    read,
    write,
    cache,
    sector,
    requests,
    sys,
    hashlib,
    time,
    np,
)
import files109
from collections import Counter

file = "hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv"
digest = "97e81f6c01716a431379ab6bd37d1182b611a485107110e0eba830f817ba7a8f"


def rows(f):
    return read(Path(f) if Path(f).exists() else base / f)


def select():
    if len(sys.argv) > 2:
        files109.root = Path(sys.argv[2])
    cat = Path(file)
    if not cat.exists():
        r = requests.get(
            "https://archive.stsci.edu/hlsps/tess-ebs/" + file, timeout=100
        )
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == digest
        cat.write_bytes(r.content)
    assert hashlib.sha256(cat.read_bytes()).hexdigest() == digest
    data = read(cat)
    cnt = Counter(v["tess_id"] for v in data)
    stars = files109.catalog(select=cnt)
    skip = {
        r["tic"]
        for table in ("twinlist", "emberpool")
        for r in read(base / (table + ".csv"))
    } | {"199574208"}
    out = []
    for r in data:
        k = r["tess_id"]
        if (
            k not in stars
            or k in skip
            or cnt[k] != 1
            or r["signal_id"] != "1"
            or len(stars[k]) < 5
        ):
            continue
        try:
            p, m, e, w, d1, d2, x1, x2, w2, T = [
                float(r[v])
                for v in (
                    "period",
                    "morph_coeff",
                    "bjd0",
                    "prim_width_2g",
                    "prim_depth_2g",
                    "sec_depth_2g",
                    "prim_pos_2g",
                    "sec_pos_2g",
                    "sec_width_2g",
                    "Tmag",
                )
            ]
        except ValueError:
            continue
        err = abs((x2 - x1) % 1 - 0.5)
        q = min(d1, d2) / max(d1, d2)
        if not (
            0.8 < p < 6
            and m < 0.55
            and d1 > 0.03
            and d2 > 0.02
            and q > 0.33
            and err < 0.009
            and 0.018 < min(w, w2)
            and max(w, w2) < 0.115
            and T < 14
        ):
            continue
        if not (1000 < e < 2100 and abs((x1 + 0.5) % 1 - 0.5) < 0.018):
            continue
        files = stars[k]
        held = files[1::3]
        train = [f for f in files if f not in held]
        # Rank by approximate photon sensitivity at a reference total mass.
        width = (w + w2) * 0.5
        a = (2 * p * p) ** (1 / 3) * 4.2083 * np.sin(np.pi * width) * 0.5
        rank = T + 5 * np.log10(a) - 1.25 * np.log10(len(files))
        out.append(
            dict(
                tic=k,
                tmag=T,
                p=p,
                e=e,
                morph=m,
                primary=d1,
                secondary=d2,
                width=width,
                delta=err,
                priority=rank,
                train=" ".join(train),
                test=" ".join(held),
            )
        )
    out.sort(key=lambda r: (r["priority"], r["tic"]))
    # Interleave broad ranges of sensitivity, keeping the longest sequences
    # distributed among discovery groups.
    for i, r in enumerate(out):
        r["group"] = 1 + i % 8
    write("pairlist.csv", out)
    print(len(data), len(out))
    for b in range(1, 9):
        a = [r for r in out if r["group"] == b]
        print(
            b,
            len(a),
            sum(len(r["train"].split()) for r in a),
            sum(len(r["test"].split()) for r in a),
        )


def systems(b):
    for row in rows("pairlist.csv"):
        if int(row["group"]) == b:
            yield {
                k: v if k in ("tic", "train", "test") else float(v)
                for k, v in row.items()
            }


def fetch(b, mode):
    assert mode in ("train", "test")
    if mode == "test":
        assert (base / f"pairpred{b}.csv").is_file()
    cache.mkdir(exist_ok=True)
    out = []
    for r in systems(b):
        for name in r[mode].split():
            for j in range(4):
                try:
                    sha, n = collect(name)
                    break
                except requests.RequestException as exc:
                    print("retry", name, str(exc)[:100], flush=True)
                    if j == 3:
                        raise
                    time.sleep(15 * (j + 1))
            out.append(dict(tic=r["tic"], name=name, sector=sector(name), sha=sha, n=n))
        print(r["tic"], len(out), sum(v["n"] for v in out), flush=True)
    write(f"pair{mode}{b}.csv", out)


if __name__ == "__main__":
    if sys.argv[1] == "select":
        select()
    else:
        fetch(int(sys.argv[2]), sys.argv[1])

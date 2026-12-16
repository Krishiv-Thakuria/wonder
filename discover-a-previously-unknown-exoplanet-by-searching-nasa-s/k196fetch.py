"""Download Kepler-196 target pixel files for the same assigned quarters."""

from kestfetch import Path, re, root, get, write, sha256, requests, fits
from daypairs import meta


def files():
    _, _, plan = meta("6587002")
    key = "006587002"
    prefix = f"kepler/public/target_pixel_files/{key[:4]}/{key}/"
    ledger = []
    with requests.Session() as s:
        index = Path("k196index.txt")
        if not index.is_file():
            text = get(s, root + "?list-type=2&prefix=" + prefix).decode()
            ids = sorted(
                set(re.findall("kplr" + key + r"-[0-9]+_lpd-targ[.]fits[.]gz", text))
            )
            assert len(ids) >= len(plan)
            index.write_text("\n".join(ids) + "\n")
        ids = set(index.read_text().split())
        for r in sorted(plan, key=lambda x: int(x["q"])):
            name = r["name"].replace("_llc.fits", "_lpd-targ.fits.gz")
            assert name in ids, name
            f = Path(name)
            if not f.exists():
                data = get(s, root + prefix + name)
                assert data[:2] == b"\x1f\x8b"
                f.write_bytes(data)
            hdr = fits.getheader(name, 0)
            assert int(hdr["KEPLERID"]) == int(key) and hdr["QUARTER"] == int(r["q"])
            ledger.append(
                dict(
                    q=r["q"],
                    sample=r["sample"],
                    name=name,
                    channel=hdr["CHANNEL"],
                    sha=sha256(f.read_bytes()).hexdigest(),
                )
            )
            print(r["q"], name, hdr["CHANNEL"], f.stat().st_size, flush=True)
    write("k196files.csv", ledger)


if __name__ == "__main__":
    files()

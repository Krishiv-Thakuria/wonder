"""Store the ledger as two small files that can be read as CSV independently."""

from pathlib import Path
import gzip, sys, hashlib


def split():
    rows = Path("backwindows.csv").read_bytes().splitlines(keepends=True)
    assert len(rows) == 61199
    for x, subset in [("a", rows[1:30600]), ("b", rows[30600:])]:
        Path("backwindows_" + x + ".csv.gz").write_bytes(
            gzip.compress(rows[0] + b"".join(subset), mtime=0)
        )


def restore():
    a, b = [
        gzip.decompress(Path("backwindows_" + x + ".csv.gz").read_bytes()) for x in "ab"
    ]
    assert a.split(b"\n", 1)[0] == b.split(b"\n", 1)[0]
    raw = a + b.split(b"\n", 1)[1]
    assert raw.count(b"\n") == 61199
    out = Path("backwindows.csv.gz")
    if out.exists():
        assert gzip.decompress(out.read_bytes()) == raw
    else:
        out.write_bytes(gzip.compress(raw, mtime=0))
    print(hashlib.sha256(raw).hexdigest())


if __name__ == "__main__":
    if "--split" in sys.argv:
        split()
    restore()

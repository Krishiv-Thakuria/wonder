"""Distribute derived tables in independently readable gzip CSV parts, verify byte identity."""

from pathlib import Path
from hashlib import sha256
import csv, gzip, io, sys


def put(path, raw):
    if path.exists():
        assert path.read_bytes() == raw, str(path)
    else:
        with path.open("xb") as h:
            h.write(raw)


def pack(stem):
    assert Path(stem).name == stem
    f = Path(stem + ".csv")
    raw = f.read_bytes()
    header, *body = raw.splitlines(keepends=True)
    assert raw == header + b"".join(body) and body
    index = []
    for start in range(0, len(body), 5000):
        data = header + b"".join(body[start : start + 5000])
        assert len(list(csv.DictReader(io.StringIO(data.decode())))) == min(
            5000, len(body) - start
        )
        binary = gzip.compress(data, mtime=0)
        assert len(binary) < 2_000_000
        name = stem + f"_part{1 + start // 5000:02}.csv.gz"
        put(Path(name), binary)
        index.append((name, sha256(data).hexdigest(), sha256(raw).hexdigest()))
    stream = io.StringIO()
    table = csv.writer(stream, lineterminator="\n")
    table.writerow(["filename", "sha_plain", "sha_total"])
    table.writerows(index)
    put(Path(stem + "_parts.csv"), stream.getvalue().encode())
    return unpack(stem)


def unpack(stem):
    assert Path(stem).name == stem
    index = list(csv.DictReader(Path(stem + "_parts.csv").read_text().splitlines()))
    output = bytearray()
    for i, row in enumerate(index, 1):
        f = Path(stem + f"_part{i:02}.csv.gz")
        assert f.name == row["filename"]
        plain = gzip.decompress(f.read_bytes())
        assert sha256(plain).hexdigest() == row["sha_plain"]
        first, rest = plain.split(b"\n", 1)
        if i == 1:
            header = first
            output.extend(first + b"\n")
        assert header == first
        output.extend(rest)
    assert {r["sha_total"] for r in index} == {sha256(output).hexdigest()}
    put(Path(stem + ".csv"), bytes(output))
    print(stem, len(index), len(output), sha256(output).hexdigest())


if __name__ == "__main__":
    for stem in sys.argv[2:]:
        {"pack": pack, "unpack": unpack}[sys.argv[1]](stem)

"""Fetch only small numeric inputs. No contributor programs."""

from pathlib import Path
import hashlib, urllib.parse, urllib.request, csv, io


def canonical(raw):
    rows = list(csv.reader(io.StringIO(raw.decode())))
    assert len(rows) == 7847 and len(set(r[0] for r in rows[1:])) == 7846
    f = io.StringIO()
    csv.writer(f, lineterminator="\n").writerows(
        [rows[0]] + sorted(rows[1:], key=lambda r: int(r[0]))
    )
    return f.getvalue().encode()


def inputs():
    Path("data").mkdir(exist_ok=True)
    for rel in (
        Path("inputs.txt").read_text() + Path("prior_inputs.txt").read_text()
    ).splitlines():
        p = Path("data") / Path(rel).name
        raw = (
            p.read_bytes()
            if p.exists()
            else urllib.request.urlopen(
                "https://seticommons.org" + rel, timeout=60
            ).read(2000000)
        )
        assert hashlib.sha256(raw).hexdigest() == rel.split("/")[2]
        if not p.exists():
            p.write_bytes(raw)
    p = Path("data/all.csv")
    url = "https://irsa.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode(
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY=Path("all.adql").read_text().strip(),
        )
    )
    raw = (
        p.read_bytes()
        if p.exists()
        else urllib.request.urlopen(url, timeout=150).read(2500000)
    )
    assert (
        hashlib.sha256(canonical(raw)).hexdigest()
        == Path("irsa_hash.txt").read_text().strip()
    )
    if not p.exists():
        p.write_bytes(canonical(raw))
    print("Verified inputs")


if __name__ == "__main__":
    inputs()

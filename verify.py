"""Cross-check replay tables against the frozen J2 references and named declarations."""

from pathlib import Path
import csv, hashlib, math

root = Path(__file__).resolve().parent
out = root / "replay" / "out"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(name):
    with (out / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def check():
    pins = {
        Path(rel).name: h
        for h, rel in (
            s.split()
            for s in (root / "replay" / "OUTPUT.sha256").read_text().splitlines()
        )
    }
    assert len(pins) == 48
    for name, h in pins.items():
        if digest(out / name) != h:
            raise ValueError(name)
    n = fields = 0
    for path in sorted((root / "reference").glob("*.csv")):
        assert digest(path) == pins[path.name]
        n += 1
        with path.open() as f:
            for row in csv.DictReader(f):
                fields += len(row)
    assert n == 13
    tables = {p.stem: table(p.stem) for p in (root / "reference").glob("*.csv")}
    tables["present"] = table("present")
    with (root / "declared.csv").open() as f:
        declarations = list(csv.DictReader(f))
    seen = set()
    index = {}
    for r in declarations:
        if r["name"] in seen:
            raise ValueError(r["name"])
        seen.add(r["name"])
        keys = dict(pair.split("=") for pair in r["match"].split("|"))
        tag = r["file"], tuple(keys)
        if tag not in index:
            index[tag] = {}
            for data in tables[r["file"]]:
                ident = tuple(data[k] for k in keys)
                if ident in index[tag]:
                    raise ValueError(("nonunique row", tag, ident))
                index[tag][ident] = data
        value = float(index[tag][tuple(keys.values())][r["field"]])
        if not math.isclose(
            value, float(r["value"]), rel_tol=0, abs_tol=float(r["absolute_tolerance"])
        ):
            raise ValueError((r["name"], value, r["value"]))
    print(
        "48 output digests match J2,",
        n,
        "attached reference tables plus regenerated present, attached tables with",
        fields,
        "fields,",
        len(seen),
        "named checks pass",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()

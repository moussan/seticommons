"""Reproject exact local public cache only. No fetching or executing upstream code."""

from pathlib import Path
import csv, hashlib, sys, re, json
from collections import Counter

if __name__ == "__main__":
    raw, public, hg = map(Path, sys.argv[1:4])
    compare = sys.argv[4:] == ["--compare"]
    assert len(sys.argv) == 4 or compare
    sources = json.loads(Path("sources.json").read_text())
    for k, x in sources.items():
        p = hg if k == "hg" else public / (k + ".csv") if "_" in k else raw / k
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        if digest != x["sha256"]:
            if not compare or "_" in k:
                raise ValueError(f"{k} unexpected digest {digest}")
            print("Different raw bytes", k, digest, "checking projected fields only")
    Path("data").mkdir(exist_ok=True)

    def tables(path):
        n = 0
        with path.open(encoding="latin1") as f:
            for line in f:
                if line.startswith("#Table"):
                    n += 1
                if line.startswith("recno"):
                    cols = line.strip().split("\t")
                if line.split("\t")[0].strip().isdigit():
                    yield n, dict(
                        zip(
                            cols,
                            map(str.strip, line.rstrip("\n").split("\t")),
                            strict=True,
                        )
                    )

    def save(name, fields, rows):
        if compare:
            keys = fields.split()

            def canonical(records):
                return sorted(tuple(r[k] for k in keys) for r in records)

            with open("data/" + name + ".csv") as f:
                assert canonical(rows) == canonical(csv.DictReader(f)), name
            print(name, "agrees")
            return
        with open("data/" + name + ".csv", "w") as f:
            w = csv.DictWriter(f, fields.split(), extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    ledger = list(csv.DictReader((public / "radial_rows.csv").open()))
    H = {r["hip"] for r in ledger if r["hip"]}
    S = {r["source_id"] for r in ledger if r["source_id"]}
    save("ledger", "recno hip source_id quality", ledger)
    save(
        "axes",
        "hip source_id cee cen cnn",
        csv.DictReader((public / "matched_axes.csv").open()),
    )
    save("gcs", "recno HIP VMAG mass fb clmass chmass", (r for n, r in tables(raw / "gcs")))
    count = Counter()

    def subset():
        for n, r in tables(hg):
            count["hg"] += 1
            if r["HIP"] in H or r["Gaia"] in S:
                yield r

    save(
        "hg",
        "HIP Gaia RA_ICRS DE_ICRS RV plx e_plx pmRA pmDE e_pmRA e_pmDE pmRApmDEcor e_pmRAhg e_pmDEhg pmRApmDEhg EpochRAgaia EpochDEgaia EpochRAhip EpochDEhip",
        subset(),
    )
    s = []
    v = []
    for n, r in tables(raw / "sou"):
        count["sou"] += 1
        if re.fullmatch("HIP0*[0-9]+", r["ID"]):
            r["hip"] = str(int(r["ID"][3:]))
            if r["hip"] in H:
                (s if n == 1 else v).append(r)
    save("std", "hip ID N RA_ICRS DE_ICRS Epoch", s)
    save("visits", "hip recno Instr JD e_RV Mask", v)
    print(count, len(s), len(v))
    assert all(count[k] == sources[k]["rows"] for k in count)

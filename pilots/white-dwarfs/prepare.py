"""Download a pinned release and expose only the pilot partition to the analysis."""
import csv, hashlib, json, re, sys
from pathlib import Path
from urllib.request import urlopen

COMMIT = "023dba3176ac367c6cf2b5968847a80d79e3c594"
SOURCE = f"https://raw.githubusercontent.com/jamietwilliams/PEWDD/{COMMIT}/PEWDD.csv"
DIGEST = "ed65260aa5b130198468ae8e482794868119f7f0e754cd53fbb5dd7d8baf83d3"
ELEMENTS = ("Fe","Cr","Ni","O","S")
def make_pilot(src):
    if not src.exists():
        with urlopen(SOURCE, timeout=60) as response:
            data = response.read(1594729)
        if hashlib.sha256(data).hexdigest() != DIGEST:
            raise ValueError("Download does not match pinned release")
        with src.open("xb") as f:
            f.write(data)
    if hashlib.sha256(src.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Local source differs from the pinned release")
    use, reserve = set(), set()
    excluded = held = used = total = 0
    names = ["source_id", "record", "Star", "Paper", "T_eff","atmosphere","origin"]
    for el in ELEMENTS:
        names.extend([f"log({el}/H(e))", f"log({el}/H(e))e", "Sinking_time_"+el])
    with src.open(encoding="utf-8-sig",newline="") as f, open("pilot.csv","w",newline="",encoding="utf-8") as out:
        data = csv.DictReader(f)
        assert set(names[2:]) <= set(data.fieldnames)
        w = csv.DictWriter(out,fieldnames=names,lineterminator="\n")
        w.writeheader()
        for total,row in enumerate(data,1):
            found = re.search(r"(?<![0-9])([1-9][0-9]{9,18})$",row["Gaia_designation"].strip())
            if found is None:
                excluded += 1
                continue
            source = found.group(1)
            if int(hashlib.sha256(source.encode("ascii")).hexdigest(),16) % 3 == 0:
                reserve.add(source)
                held += 1
                continue
            use.add(source)
            used += 1
            w.writerow(dict(source_id=source,record=total,**{h:row[h] for h in names[2:]}))
    assert not use.intersection(reserve) and used+excluded+held == total
    result = dict(total_rows=total,unusable_id_rows=excluded,pilot_rows=used,pilot_ids=len(use),
                  reserved_rows=held,reserved_ids=len(reserve),source=SOURCE,sha256=DIGEST)
    Path("partition.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result)
if __name__ == "__main__":
    make_pilot(Path(sys.argv[1] if len(sys.argv)>1 else "PEWDD.csv"))

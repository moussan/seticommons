"""Small review tables from the full schedule. All IDs remain exact strings."""

import csv
from pathlib import Path


def read(name):
    with open(Path("results") / (name + ".csv")) as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with open(Path("results") / (name + ".csv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


current = [r for r in read("visits") if r["mode"] == "route" and r["trial"] == "0"]
save("holdout", [r for r in current if r["split"] == "test"])
index = {(r["source_id"], r["policy"]): r for r in current}
reasons = []
for r in read("catalog"):
    line = dict(source_id=r["source_id"], group=r["group"], split=r["split"])
    for p in "ABCD":
        k = (r["source_id"], p)
        if k in index:
            reason = index[k]["start_utc"]
        elif p == "A" and r["current"] == "0":
            reason = "outside_current"
        elif p == "B" and float(r["probability"]) == 0:
            reason = "zero_delayed"
        elif p == "D" and r["random_pool"] == "0":
            reason = "outside_modular"
        elif r["accessible_somewhere"] == "0":
            reason = "no_altitude_grid_hit"
        else:
            reason = "unselected_under_route_and_budget"
        line[p] = reason
    reasons.append(line)
save("disposition", reasons)

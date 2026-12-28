"""Rebuild the pre-specified retrospective routes. Never replace trial zero."""

from common import *
from schedule import Sky, route

WOLF = 3864972938605115520


def partition(g, j):
    if j in (0, 13):
        sp = g.split.copy()
        if j == 13:
            assert sp[g.ids == WOLF].item() == "dev"
            sp[g.ids == WOLF] = "test"  # one row per intact group
        return sp
    return np.array(
        [
            (
                "dev"
                if int.from_bytes(
                    hashlib.sha256(f"etz28-recheck:{j}:{i}".encode()).digest()[:8],
                    "big",
                )
                % 3
                == 0
                else "test"
            )
            for i in g.group
        ]
    )


def main():
    g = catalog()
    A, P = nominal(g)
    score = P * survival(limit() * g.d**2, 1, 1e11, 1e16)
    skies = [Sky(b, g) for b in range(8)]
    visits = []
    sample = []
    for j in range(14):
        sp = partition(g, j)
        for split in ["dev", "test"]:
            near = np.lexsort((g.ids, g.d))
            near = near[sp[near] == split]
            reply = near[np.argsort(-score[near], kind="stable")]
            lists = dict(A=near[A[near]], B=reply[score[reply] > 0], C=near)
            sample.append(
                dict(
                    trial=j,
                    split=split,
                    groups=len(near),
                    under10=int((g.d[near] < 10).sum()),
                    under20=int((g.d[near] < 20).sum()),
                    A=len(lists["A"]),
                    B=len(lists["B"]),
                    Wolf=int(WOLF in g.ids[near]),
                )
            )
            if j:
                for mode in ("route", "flat"):
                    for policy, order in lists.items():
                        v = route(g, skies, order, split, mode, policy, j)
                        assert len({r["group"] for r in v}) == len(v)
                        assert all(r["source_id"] in g.ids[order] for r in v)
                        visits.extend(v)
        print("partition", j, flush=True)
    write("retro_visits", visits)
    write("composition", sample)


if __name__ == "__main__":
    main()

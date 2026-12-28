"""Reconstruct the six pinned projections, allowing changes to VizieR metadata only
insofar as every projected byte still matches. No internet access."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent / "replay"
cache = Path(sys.argv[1]).resolve()
pins = {
    name: digest
    for digest, name in (
        r.split() for r in (root / "INPUT.sha256").read_text().splitlines()
    )
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if not __debug__:
    raise RuntimeError("Assertions must be enabled")
for name in ["sources.json", "project.py"]:
    if sha(root / name) != pins[name]:
        raise ValueError(name)
with tempfile.TemporaryDirectory() as work:
    tmp = Path(work)
    inputs = json.loads((root / "sources.json").read_text())
    for k, item in inputs.items():
        name = {
            "hg": "hg.tsv",
            "radial_rows": "radial_rows.csv",
            "matched_axes": "matched_axes.csv",
        }.get(k, k)
        actual = sha(cache / name)
        if actual != item["sha256"]:
            if k not in ("hg", "sou", "gcs"):
                raise ValueError(name)
            print(
                "Different raw archive bytes",
                name,
                actual,
                "requiring exact projection",
            )
            item["sha256"] = actual
    # The canonical manifest stays immutable. Only the temporary parser sees
    # the current raw hashes, and the original projection hashes are mandatory.
    (tmp / "sources.json").write_text(json.dumps(inputs))
    subprocess.run(
        [
            sys.executable,
            str(root / "project.py"),
            str(cache),
            str(cache),
            str(cache / "hg.tsv"),
        ],
        cwd=tmp,
        check=True,
    )
    names = [k for k in pins if k.startswith("data/")]
    assert len(names) == 6
    for name in names:
        if sha(tmp / name) != pins[name]:
            raise ValueError("Projected field or row order differs: " + name)
        if (root / name).exists() and sha(root / name) != pins[name]:
            raise ValueError("Existing input differs: " + name)
    (root / "data").mkdir(exist_ok=True)
    for name in names:
        if not (root / name).exists():
            shutil.copyfile(tmp / name, root / name)
    print("All six projected digests agree")

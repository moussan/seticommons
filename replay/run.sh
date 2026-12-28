#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -c 'import numpy,sys; assert __debug__ and sys.version_info[:3]==(3,12,3) and numpy.__version__=="2.5.5";print(sys.version,numpy.__version__)'
sha256sum --quiet -c INPUT.sha256
python3 select_stars.py
python3 physics.py
python3 controls.py
python3 verify.py
if [[ "${1:-}" == "--check" ]]; then exit 0; fi
python3 -c 'from trials import GRID,ANCHORS,CASES
for case in ("base",)+CASES:
 for t in (GRID if case=="base" else ANCHORS): print(t,case)' | xargs -P "${JOBS:-4}" -n2 python3 trials.py
python3 decisions.py
python3 paired.py
sha256sum --quiet -c OUTPUT.sha256
python3 check_tables.py > CHECK.txt
python3 figure.py
sha256sum --quiet -c EXTRA.sha256
echo "All J2 products match."

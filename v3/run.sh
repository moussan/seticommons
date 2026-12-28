#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
python3 ../catalogues.py "$@"
cp ../v2/by_star.csv ../v2/long_only.csv .
python3 choose.py
python3 addendum.py
grep -v '  nasa.csv$' ADDENDUM.sha256 | sha256sum -c -
grep -v '\.tsv$' FROZEN.sha256 | sha256sum -c -
sha256sum -c PARENT.sha256
python3 inputs.py "$@"
sha256sum -c MANIFEST.sha256
g++ -std=c++17 -O3 -Wall -Wextra external.cpp -o external
./external
python3 summarize.py
python3 common.py
python3 ancillary.py
python3 audit_math.py
python3 tests.py
sha256sum -c OUTPUTS.sha256

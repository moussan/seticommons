#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
python3 ../catalogues.py "$@"
python3 select.py
python3 cohort.py "$@"
g++ -std=c++17 -O3 -Wall -Wextra search.cpp -o search
python3 split.py
python3 infer.py
python3 diagnostics.py
python3 stress.py
g++ -std=c++17 -O3 -Wall -Wextra fold.cpp -o fold
./fold
python3 validate.py
g++ -std=c++17 -O3 -Wall -Wextra repeat.cpp -o repeat
python3 split_repeat.py
python3 stability.py
python3 tests.py
sha256sum -c OUTPUTS.sha256

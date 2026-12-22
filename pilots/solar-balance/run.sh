#!/bin/sh
# Invoke from the published pilot directory with dependencies installed.
set -eu
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
src=$(pwd)
dest=$(mktemp -d)
echo "Output directory $dest"
cd "$dest"
for step in balance simulate check plot
do
    python3 "$src/$step.py"
done
for expected in "$src"/*.csv "$src"/solar.svg
do
    cmp "$expected" "$(basename "$expected")"
done
echo "All outputs match"

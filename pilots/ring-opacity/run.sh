#!/bin/sh
# Run from this directory. Only the new temporary directory receives data or results.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
src=$(pwd)
dest=$(mktemp -d)
echo "Output directory $dest"
cd "$dest"
for step in belt check plot simulate
do
    python3 "$src/$step.py"
done
for expected in "$src"/*.csv "$src"/tilt.svg
do
    cmp "$expected" "$(basename "$expected")"
done
echo "All outputs match"

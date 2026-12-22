#!/bin/sh
set -eu
src=$(pwd)
dest=$(mktemp -d)
echo "Output directory $dest"
export OPENBLAS_NUM_THREADS=1
cd "$dest"
for step in budget compare audit store simulate chart
do
    python3 -B "$src/$step.py"
done
for file in "$src"/*.csv "$src"/io.svg
do
    cmp "$file" "$(basename "$file")"
done
echo "All tables and the chart match"

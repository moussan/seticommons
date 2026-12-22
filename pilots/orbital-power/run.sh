#!/bin/sh
set -eu
src=$(pwd)
dest=$(mktemp -d)
echo "Temporary output directory $dest"
cd "$dest"
for step in model orbit simulate figure
do
    python3 -B "$src/$step.py"
done
for f in "$src"/*.csv "$src"/recoil.svg
do
    cmp "$f" "$(basename "$f")"
done
echo 'All six tables and the chart match'

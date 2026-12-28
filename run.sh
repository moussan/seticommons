#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./env.sh
PYTHON=${PYTHON:-python3}
sha256sum -c input_hashes.txt
tail -n +2 retro_lock.txt | sha256sum -c -
for part in fetch schedule partitions verify simulate analyze diagnostics extract retrospective precision tests precision_tests; do
    echo "$part"
    "$PYTHON" "$part.py"
done
sha256sum -c schedule_hashes.txt
sha256sum -c frozen_results.txt

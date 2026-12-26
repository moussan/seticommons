#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 replay.py
python3 simulate.py
python3 challenge.py
python3 robust.py
python3 student.py

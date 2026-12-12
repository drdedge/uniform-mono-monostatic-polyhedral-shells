#!/bin/sh
# Standard library only. Run from any directory with Python 3.12.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IBS proof/verify.py
python3 -IBS proof/tests.py
python3 -IBS scripts/replay.py
python3 -IBS scripts/polygon_tests.py
python3 -IBS scripts/polygons.py
python3 -IBS transfer/homotopy.py
python3 -IBS transfer/offsets.py
python3 -IBS transfer/polar.py
python3 -IBS transfer/mixture.py
echo 'Uniform shell study passed'

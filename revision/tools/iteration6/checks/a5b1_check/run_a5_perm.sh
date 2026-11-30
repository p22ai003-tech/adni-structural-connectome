#!/bin/bash
# corrected Freedman-Lane permutation test: (1) the spec's seed with this check's guess at the draw scheme, P = 500;
# (2) an independent stream, P = 2,000.
cd "$(dirname "$0")"
echo 900 > /proc/self/oom_score_adj 2>/dev/null
PY=../../../.venv/bin/python
nice -n 10 $PY -W ignore a5_check.py perm 500 20261118
nice -n 10 $PY -W ignore a5_check.py perm 2000 777
echo PERMDONE

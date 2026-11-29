#!/bin/bash
# B1 Monte Carlo replicates with independent seeds (not the spec's stream): one at B = 100,000, ten at B = 10,000.
cd "$(dirname "$0")"
echo 900 > /proc/self/oom_score_adj 2>/dev/null
PY=../../../.venv/bin/python
nice -n 10 $PY b1_check.py 100000 271828 B100000_indep
for s in 1001 1002 1003 1004 1005 1006 1007 1008 1009 1010; do nice -n 10 $PY b1_check.py 10000 $s B10000_rep$s; done
echo ALLDONE

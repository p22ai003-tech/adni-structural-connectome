#!/bin/bash
# Seed stability: Phase 2 P2 and Phase 1 C2 under ten independent seeds (B = 2,000 each) per ruler; at most 30 processes at once.
cd "$(dirname "$0")"
PY=/home/ec2-user/fsl/bin/python
for s in 101 102 103 104 105 106 107 108 109 110; do
  for r in MNI PP CTRL; do nice -n 10 $PY p2_check.py $r P2 2000 $s > logs/seed_p2_${r}_$s.log 2>&1 & done
done
wait
for s in 101 102 103 104 105 106 107 108 109 110; do
  for r in MNI PP CTRL; do nice -n 10 $PY p1_check.py $r C2 2000 $s > logs/seed_p1_${r}_$s.log 2>&1 & done
done
wait
echo ALLDONE

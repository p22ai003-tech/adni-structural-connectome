#!/bin/bash
# item 3d: seed fragility of the exception-edge SR-LR (EX only), B = 2000, own seeds; at most 6 at a time
PY=/home/ec2-user/exp/docs/iit_dipanjan/tools/.venv/bin/python; C=/data/derivatives/recipe_v4/chains
cd /data/derivatives/recipe_v4/chains/act3m/phase1to5_dxscan/independent_check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
jobs_=()
run(){ nice -n 15 $PY -I code2/c3_phase1.py srlr "$1" "$2" 2000 "outputs2/c3_srlr_$3_s$2.json" EX > "outputs2/c3_srlr_$3_s$2.log" 2>&1; }
n=0
for s in 111 222 333 444 555 666 777 888 999 1234 2345; do
  run $C/act3m/phase1to5_dxscan/scan $s 3M_scan & n=$((n+1)); [ $((n % 6)) -eq 0 ] && wait
done
for s in 11 22 33 44 55 66 77 88 99 111; do
  run $C/act10m_r2/phase1to5_dxscan/scan $s 10M_scan & n=$((n+1)); [ $((n % 6)) -eq 0 ] && wait
done
wait; echo all done

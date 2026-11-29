#!/bin/bash
# Independent check (code2), item 3d, complete: every per-seed bootstrap the check holds (B = 2000), then the summary
# outputs2/c3_seed_summary.txt that Supplementary Table S36's seed note and p15_act3m_compare.py read.
# Added to the release afterwards. c3_seeds.sh (unchanged) holds only the last batch; the check also ran the chain's seed,
# 20261024, on three runs (TR and EX) and a first batch of 3M seeds. This script runs all of them, as they were run, at most
# 6 at a time. 3M_off (act3m's switch-off run, enrolment labels) is run only when that run exists; no document reads it.
PY=/home/ec2-user/exp/docs/iit_dipanjan/tools/.venv/bin/python; C=/data/derivatives/recipe_v4/chains
CODE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
O=$C/act3m/phase1to5_dxscan/independent_check/outputs2
mkdir -p "$O" || exit 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run(){ nice -n 15 $PY -I "$CODE/c3_phase1.py" srlr "$1" "$2" 2000 "$O/c3_srlr_$3_s$2.json" "$4" > "$O/c3_srlr_$3_s$2.log" 2>&1 || echo "FAILED $3 seed $2"; }
n=0; go(){ run "$@" & n=$((n+1)); [ $((n % 6)) -eq 0 ] && wait; }
S3=$C/act3m/phase1to5_dxscan/scan; S10=$C/act10m_r2/phase1to5_dxscan/scan; OFF3=$C/act3m/phase1to5_dxscan/off
go $S3 20261024 3M_scan TR,EX; go $S10 20261024 10M_scan TR,EX
if [ -f "$OFF3/phase1/features_qc.csv" ]; then go $OFF3 20261024 3M_off TR,EX; else echo "no $OFF3: 3M_off not run"; fi
go $S3 11 3M_scan TR,EX
for s in 22 33 44 55 66 77 88 99; do go $S3 $s 3M_scan EX; done
for s in 111 222 333 444 555 666 777 888 999 1234 2345; do go $S3 $s 3M_scan EX; done
for s in 11 22 33 44 55 66 77 88 99 111; do go $S10 $s 10M_scan EX; done
wait
$PY -I "$CODE/c3_seed_summary.py" "$O"

#!/bin/bash
# Waits for the switch-off run to finish, verifies act10m_noflag_r2 (no DIFFERS allowed), then runs Phase 4 on labels at
# the scan (iteration 4's PHC rule and the PHC fix) for both roots, 14 worker slots (one Phase 4 engine at a time).
set -u
H=/home/ec2-user/exp/docs/iit_dipanjan/tools/phase1to5_dxscan; L=/data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/_launch_logs
until grep -q "finished in" $L/run_off.log; do sleep 20; done
cd $H
nice -n 15 ../.venv/bin/python -I p15_verify.py act10m_noflag_r2 > $L/verify_noflag_off.log 2>&1
if ! grep -q "^no DIFFERS" $L/verify_noflag_off.log; then echo "noflag off verification shows DIFFERS: scan Phase 4 not started" >> $L/run_scan_p4.log; exit 1; fi
for r in act10m_r2 act10m_noflag_r2; do
  [ -f /data/derivatives/recipe_v4/chains/$r/phase1to5_dxscan/scan/logs/done/p1_audit ] || { echo "$r scan p1_audit not done" >> $L/run_scan_p4.log; exit 1; }
done
nice -n 15 /home/ec2-user/exp/.venv_connectome_app/bin/python -I p15_run.py --jobs 14 --only '^p4' act10m_r2:scan act10m_noflag_r2:scan >> $L/run_scan_p4.log 2>&1

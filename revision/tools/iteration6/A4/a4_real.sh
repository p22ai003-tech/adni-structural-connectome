#!/bin/bash
# A4, the one run on real labels (after the freeze): the engines recomputed with the draws saved (Phase 2 P0, P2, P2site; Phase 1
# C0-C8, C2site), the byte check of every result file against the labels-at-scan run, then the tables.
#   ( setsid nohup a4_real.sh > <act10m_r2>/iteration6/A4/logs/a4_real.log 2>&1 & )     (not niced itself: it6_run.py starts its
#   stages at nice 10, the tables run at nice 10)
set -uo pipefail
echo 900 > /proc/self/oom_score_adj 2>/dev/null || true
T=/home/ec2-user/exp/docs/iit_dipanjan/tools; H=$T/iteration6; PY=$T/.venv/bin/python; APY=/home/ec2-user/exp/.venv_connectome_app/bin/python
O=/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/A4
say() { echo "$(date -u +%FT%TZ) $*"; }
$PY -I $H/A3/it6_common.py gate A4 || exit 3
say "A4 real run: gate passed"
$APY -I $H/A3/p15/it6_run.py --jobs 12 a4:run > $O/logs/recompute_run.log 2>&1 || { say "recompute or byte check failed: see recompute_run.log"; exit 1; }
say "$(tail -1 $O/logs/recompute_run.log)"
nice -n 10 $PY -I $H/A4/a4_tost.py $O/recompute_run $O/tables_run --label real > $O/logs/tables_run.log 2>&1 || { say "tables: exit $?"; exit 1; }
say "A4 real run finished: $(tail -1 $O/logs/tables_run.log)"

#!/bin/bash
# A3, the one run on real labels (after the freeze): the control ruler, the two roots' trees in parallel, labels-at-scan Phases 1-3
# of both roots, then the tables (a3_analysis.py real; A4's bounds on both roots). Needs A4's recompute_run for the MNI 90% columns.
#   ( setsid nohup a3_real.sh > <act10m_r2>/iteration6/A3/logs/a3_real.log 2>&1 & )     (not niced itself: every step below runs at
#   nice 10; it6_run.py starts its stages at nice 10, so an outer nice would compound to 19)
set -uo pipefail
echo 900 > /proc/self/oom_score_adj 2>/dev/null || true
H=/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/A3; T=/home/ec2-user/exp/docs/iit_dipanjan/tools
PY=$T/.venv/bin/python; APY=/home/ec2-user/exp/.venv_connectome_app/bin/python
C=/data/derivatives/recipe_v4/chains; O=$C/act10m_r2/iteration6/A3; L=$O/logs
say() { echo "$(date -u +%FT%TZ) $*"; }
$PY -I $H/it6_common.py gate A3 || exit 3
say "A3 real run: gate passed"
[ -f $O/rulers/ruler_cnscan_real.npz ] || nice -n 10 $PY -I $H/a3_ruler.py real > $L/ruler_real.log 2>&1 || { say "ruler failed"; exit 1; }
say "ruler: $(tail -1 $L/ruler_real.log | cut -c1-300)"
for r in act10m_r2_it6_pp act10m_r2_it6_ctrl; do nice -n 10 $H/a3_root.sh $r > $L/root_$r.log 2>&1 & done
wait
for r in act10m_r2_it6_pp act10m_r2_it6_ctrl; do [ -f $C/$r/logs/done/build_tree ] || { say "$r: tree not built"; exit 1; }; done
say "trees built"
$APY -I $H/p15/it6_run.py --jobs 26 a3:act10m_r2_it6_pp a3:act10m_r2_it6_ctrl > $L/phases_real.log 2>&1 || { say "phases failed"; exit 1; }
say "phases done"
until [ -f $C/act10m_r2/iteration6/A4/recompute_run/check95.json ]; do sleep 30; done     # A4's draws for the MNI rows
nice -n 10 $PY -I $H/a3_analysis.py real > $L/analysis_real.log 2>&1 || { say "analysis failed"; exit 1; }
for k in pp ctrl; do
  nice -n 10 $PY -I $T/iteration6/A4/a4_tost.py $C/act10m_r2_it6_$k/phase1to5_dxscan/scan $O/tables_real/a4_tost_$k --label $k > $L/tost_real_$k.log 2>&1 || say "tost $k: exit $?"
done
say "A3 real run finished"

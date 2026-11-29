#!/bin/bash
# Iteration 6, A3: one new chain root on the act10m_r2 connectomes (the same input folders, the same settings as act10m_r2 except
# the length ruler) - the part of run_chain.sh before its phases: init, exclusions, the 35-stage tree (build_tree.sh).
# Phases 1-3 then run on labels at the scan (a3_p15_run.py), never on this root's own enrolment labels; no documents.
#   a3_root.sh <root>      roots and their settings: it6_common.py ROOTS; real-label roots refuse unless SPEC_A3 is frozen
# Ledger <root>/logs/chain_status.tsv; a restart skips finished stages (chain_lib.sh). Launch:
#   ( setsid nohup nice -n 10 a3_root.sh <root> > <A3 out>/logs/root_<root>.log 2>&1 & )
set -uo pipefail
echo 900 > /proc/self/oom_score_adj 2>/dev/null || true
NAME=${1:-}
H=/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/A3; T=/home/ec2-user/exp/docs/iit_dipanjan/tools
APY=/home/ec2-user/exp/.venv_connectome_app/bin/python; PY=$T/.venv/bin/python; C=/data/derivatives/recipe_v4/chains; IN=$C/inputs/act10m_r2
OUT6=$C/act10m_r2/iteration6/A3
case "$NAME" in
  act10m_r2_it6_pp_reh)   MEAS=per_person;         LAB=shuffled ;;
  act10m_r2_it6_ctrl_reh) MEAS=control_median_act; LAB=shuffled; REF=$OUT6/rulers/ruler_cnscan_rehearsal.npz ;;
  act10m_r2_it6_pp)       MEAS=per_person;         LAB=real ;;
  act10m_r2_it6_ctrl)     MEAS=control_median_act; LAB=real; REF=$OUT6/rulers/ruler_cnscan_real.npz ;;
  *) echo "a3_root.sh: unknown root '$NAME'" >&2; exit 2 ;;
esac
if [ "$LAB" = real ]; then $PY -I $H/it6_common.py gate A3 || exit 3; fi
export SC_DENSITY_FLOOR=none SC_SMC=hold_out IIT_PRIMARY_SAMPLE=adni3 IIT_LENGTH_MEASURE=$MEAS SC_N_NODES=154 IIT_R4_FIELD=wm_dice \
       IIT_R4_MIN=0 IIT_FASTSURFER=/data/derivatives/recipe_v4/derived/fastsurfer_same_visit SC_LABELS=$LAB
if [ "$LAB" = shuffled ]; then export SC_LABEL_SEED=20261118; fi
if [ -n "${REF:-}" ]; then [ -f "$REF" ] || { echo "a3_root.sh: no ruler $REF (a3_ruler.py first)" >&2; exit 2; }; export IIT_LENGTH_REF=$REF; fi
export IIT_ROOT=$C/$NAME
echo "$(date -u +%FT%TZ) a3_root.sh $NAME: length $MEAS, labels $LAB${REF:+, ruler $REF}"
$APY -I "$T/iit_chain.py" init --connectomes "$IN/aal" --dkt "$IN/dkt" || exit $?
[ -f "$IIT_ROOT/FASTSURFER_SOURCE.txt" ] || printf '%s\n' "Phase 1 covariates of this root come from the recipe's same-visit FastSurfer, as act10m_r2:" \
  "IIT_FASTSURFER=/data/derivatives/recipe_v4/derived/fastsurfer_same_visit (iteration 6, A3)." > "$IIT_ROOT/FASTSURFER_SOURCE.txt"
. "$T/chain_lib.sh"
chain_env a3_root
export IIT_LEDGER=$IIT_LOGS/chain_status.tsv IIT_JOBS=8 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
       LOKY_MAX_CPU_COUNT=8 MPLBACKEND=Agg
mkdir -p "$IIT_LOGS"
[ -f "$IIT_LEDGER" ] || printf 'stage\texit\tseconds\tlast line\n' > "$IIT_LEDGER"
chain_stage exclusions $APY -I "$T/iit_chain.py" exclusions
chain_stage build_tree "$T/rebuild/build_tree.sh" "$IIT_AROOT"
$APY -I - "$IIT_AROOT/exports/stage_status_final.csv" "$IIT_LEDGER" <<'PYEOF'
import csv, os, sys
if os.path.exists(sys.argv[1]):            # each stage of the tree, once, in the same ledger (as run_chain.sh)
    have = open(sys.argv[2]).read()
    with open(sys.argv[2], "a") as out:
        for r in csv.DictReader(open(sys.argv[1])):
            if f"tree_{r['stage']}\t" not in have:
                out.write(f"tree_{r['stage']}\t{0 if r['status'] in ('ok', 'skipped') else 1}\t{r.get('seconds', '')}\t{r['status']}\n")
PYEOF
echo "$(date -u +%FT%TZ) a3_root.sh $NAME finished; not ok: $(awk -F'\t' 'NR>1 && $2!=0' "$IIT_LEDGER" | wc -l)"

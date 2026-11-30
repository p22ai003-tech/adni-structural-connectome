#!/bin/bash
# Iteration 6, workstream W6: build the Supplementary Information v9 (it6_supp.py) on the labels-at-scan analysis.
#   run_it6_supp.sh <version it6_supp_<n>>            -> iteration6_drafts/Supplementary_Information_v9_it6_supp_<n>.docx
#   IT6_TEST=<dir> run_it6_supp.sh <version>          -> test build: document and figures under <dir>, nothing copied
# A copy of tools/iteration5/run_it5L_docs.sh (left unchanged) restricted to it6_supp.py. The analysis locations are the same
# (read only); only the output locations differ, so no iteration-5 folder is written:
#   IIT_P7      act10m_r2/iteration5_latest/figures/phase7  (READ ONLY here: numbers.json, the redrawn figures, the DKT shares table)
#   IT6_FIGOUT  act10m_r2/iteration6/docs_supp/figures_<version>  (Supplementary Figs. S1 and S2, drawn by the builder)
#   IIT_DOCS    act10m_r2/iteration6/docs_supp              (the document; then copied with cp -n to iteration6_drafts)
# Refuses a version name that is already used in either folder.
set -u; VER=$1
case "$VER" in (it6_supp_*) ;; (*) echo "REFUSED: versions are it6_supp_<n> (got $VER)"; exit 2 ;; esac
echo 900 > /proc/self/oom_score_adj 2>/dev/null || true
C=/data/derivatives/recipe_v4/chains; S=$C/act10m_r2/phase1to5_dxscan/scan; SF=$C/act10m_noflag_r2/phase1to5_dxscan/scan
F=$C/act10m_r2/iteration5_latest/figures
T=/home/ec2-user/exp/docs/iit_dipanjan/tools; PY=$T/.venv/bin/python
if [ -n "${IT6_TEST:-}" ]; then
  O=$IT6_TEST/docs; DRAFTS=""; FIGOUT=$IT6_TEST/figures_$VER
else
  O=$C/act10m_r2/iteration6/docs_supp; DRAFTS=/home/ec2-user/exp/docs/iit_dipanjan/iteration6_drafts; FIGOUT=$O/figures_$VER
  if ls "$DRAFTS"/*_"$VER".docx >/dev/null 2>&1; then echo "REFUSED: version $VER is already used in $DRAFTS"; exit 2; fi
fi
if ls "$O"/*_"$VER".docx >/dev/null 2>&1; then echo "REFUSED: version $VER is already used in $O"; exit 2; fi
[ -e "$FIGOUT" ] && { echo "REFUSED: $FIGOUT exists"; exit 2; }
export SC_DENSITY_FLOOR=none SC_SMC=hold_out IIT_PRIMARY_SAMPLE=adni3 IIT_LENGTH_MEASURE=mni_distance SC_N_NODES=154 \
       IIT_R4_FIELD=wm_dice IIT_R4_MIN=0 SC_LABELS=real IIT_FASTSURFER=/data/derivatives/recipe_v4/derived/fastsurfer_same_visit
export IIT_ROOT=$C/act10m_r2 IIT_IT4_FLAG_ROOT=$SF IIT_DOC_VERSION=$VER MPLBACKEND=Agg
export IIT_P1=$S/phase1 IIT_P2=$S/phase2 IIT_P3=$S/phase3 IIT_P4=$S/phase4 IIT_P5=$S/phase5 IIT_AROOT=$S/scratch_tree
export IIT5_P4_PHCFIX=$S/phase4_phcfix IIT5_FLAG_P4_PHCFIX=$SF/phase4_phcfix IIT5_FLAG_AROOT=$SF/scratch_tree IIT5_FLAG_CHAIN=$C/act10m_noflag_r2
export IIT5_IT4_ROOT=$C/act10m_r2 IIT5_IT4_FLAG_ROOT=$C/act10m_noflag_r2 IIT5_CMP=$C/act10m_r2/phase1to5_dxscan
export IIT_P6=$F/phase6 IIT_P7=$F/phase7 IIT_DOCS=$O IT6_FIGOUT=$FIGOUT IT5L_3M=$C/act3m/phase1to5_dxscan
export IT5L_RC3=$C/act10m_r2/iteration5_docs
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4
mkdir -p "$O" "$FIGOUT" || exit 2
[ -f "$IIT_ROOT/chain_settings.json" ] || { echo "no chain root $IIT_ROOT"; exit 2; }
cd "$T/iteration6" || exit 2
nice -n 15 "$PY" -I it6_supp.py; rc=$?
[ $rc -eq 0 ] || { echo "build failed (exit $rc); nothing copied"; exit $rc; }
[ -z "$DRAFTS" ] && { echo "test build in $O (nothing copied)"; exit 0; }
n=0
for f in "$O"/*_"$VER".docx; do
  [ -f "$f" ] || continue
  cp -n "$f" "$DRAFTS/" && [ -f "$DRAFTS/$(basename "$f")" ] && cmp -s "$f" "$DRAFTS/$(basename "$f")" \
    && { echo "copied to $DRAFTS/$(basename "$f")"; n=$((n+1)); } || { echo "COPY FAILED for $f"; exit 3; }
done
[ $n -eq 1 ] || { echo "expected exactly one new document for $VER, found $n"; exit 3; }

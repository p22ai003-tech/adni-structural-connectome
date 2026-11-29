#!/bin/bash
# Iteration 5 'latest' (11 Nov 2026): run one of the NEW builder copies for Phase 5, Phase 6, the Supplementary Information v8 and
# their figures on the labels-at-scan re-run of Phases 1-5.     run_it5L_docs.sh <builder> <new version name>
#   builders: it5L_p5.py, it5L_p6.py, it5L_supp.py (documents: version it5L_p5_<n>, it5L_p6_<n>, it5L_supp_<n>);
#             it5L_p6_figures.py, it5L_supp_figures.py (figures, .venv_connectome_app; version it5L_fig_<n>, nothing copied);
#             numbers (tools/phase7/p7_numbers.py: numbers.json in the new phase7 figure folder; version it5L_num_<n>)
# A COPY of run_it5L_chain.sh (left unchanged; it runs the Phase 1-4 copies). The analysis locations are the same; only the output
# locations change, so neither the rc3 builds (iteration5_docs/) nor the Phase 1-4 'latest' builds (iteration5_latest/p1to4/) are
# touched:
#   IIT_P6, IIT_P7   act10m_r2/iteration5_latest/figures/{phase6,phase7}   (the redrawn shared figures, legends, numbers.json)
#   IIT_DOCS         act10m_r2/iteration5_latest/docs5                      (documents; then copied with cp -n to the drafts folder)
#   IT5L_3M          act3m/phase1to5_dxscan (the 3-million-streamline re-run on labels at scan, read only)
# Refuses a builder outside the list and a document version name that is already used in either folder.
set -u; B=$1; VER=$2
case "$B" in
  (it5L_p5.py|it5L_p6.py|it5L_supp.py) case "$VER" in (it5L_p5_*|it5L_p6_*|it5L_supp_*) ;; (*) echo "REFUSED: document versions are it5L_<doc>_<n> (got $VER)"; exit 2 ;; esac ;;
  (it5L_p6_figures.py|it5L_supp_figures.py) case "$VER" in (it5L_fig_*) ;; (*) echo "REFUSED: figure versions are it5L_fig_<n> (got $VER)"; exit 2 ;; esac ;;
  (numbers) case "$VER" in (it5L_num_*) ;; (*) echo "REFUSED: numbers versions are it5L_num_<n> (got $VER)"; exit 2 ;; esac ;;
  (*) echo "REFUSED: run_it5L_docs.sh runs only it5L_p5.py, it5L_p6.py, it5L_supp.py, it5L_p6_figures.py, it5L_supp_figures.py, numbers (got $B)"; exit 2 ;;
esac
echo 900 > /proc/self/oom_score_adj 2>/dev/null || true
C=/data/derivatives/recipe_v4/chains; S=$C/act10m_r2/phase1to5_dxscan/scan; SF=$C/act10m_noflag_r2/phase1to5_dxscan/scan
F=$C/act10m_r2/iteration5_latest/figures; O=$C/act10m_r2/iteration5_latest/docs5
DRAFTS=/home/ec2-user/exp/docs/iit_dipanjan/iteration5_latest_drafts
T=/home/ec2-user/exp/docs/iit_dipanjan/tools; PY=$T/.venv/bin/python; APY=/home/ec2-user/exp/.venv_connectome_app/bin/python
if ls "$DRAFTS"/*_"$VER".docx >/dev/null 2>&1 || ls "$O"/*_"$VER".docx >/dev/null 2>&1; then
  echo "REFUSED: version $VER is already used"; exit 2; fi
export SC_DENSITY_FLOOR=none SC_SMC=hold_out IIT_PRIMARY_SAMPLE=adni3 IIT_LENGTH_MEASURE=mni_distance SC_N_NODES=154 \
       IIT_R4_FIELD=wm_dice IIT_R4_MIN=0 SC_LABELS=real IIT_FASTSURFER=/data/derivatives/recipe_v4/derived/fastsurfer_same_visit
export IIT_ROOT=$C/act10m_r2 IIT_IT4_FLAG_ROOT=$SF IIT_DOC_VERSION=$VER MPLBACKEND=Agg
export IIT_P1=$S/phase1 IIT_P2=$S/phase2 IIT_P3=$S/phase3 IIT_P4=$S/phase4 IIT_P5=$S/phase5 IIT_AROOT=$S/scratch_tree
export IIT5_P4_PHCFIX=$S/phase4_phcfix IIT5_FLAG_P4_PHCFIX=$SF/phase4_phcfix IIT5_FLAG_AROOT=$SF/scratch_tree IIT5_FLAG_CHAIN=$C/act10m_noflag_r2
export IIT5_IT4_ROOT=$C/act10m_r2 IIT5_IT4_FLAG_ROOT=$C/act10m_noflag_r2 IIT5_CMP=$C/act10m_r2/phase1to5_dxscan
export IIT_P6=$F/phase6 IIT_P7=$F/phase7 IIT_DOCS=$O IT5L_DRAFTS=$DRAFTS IT5L_3M=$C/act3m/phase1to5_dxscan
export IT5L_RC3=$C/act10m_r2/iteration5_docs
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4
for d in "$IIT_P6" "$IIT_P7" "$IIT_DOCS" "$DRAFTS"; do mkdir -p "$d" || exit 2; done
[ -f "$IIT_ROOT/chain_settings.json" ] || { echo "no chain root $IIT_ROOT"; exit 2; }
cd "$T/iteration5" || exit 2
case "$B" in
  (numbers) nice -n 15 "$APY" -I "$T/phase7/p7_numbers.py"; exit $? ;;
  (*figures*) nice -n 15 "$APY" -I "$B"; exit $? ;;
  (*) nice -n 15 "$PY" -I "$B"; rc=$? ;;
esac
[ $rc -eq 0 ] || { echo "build failed (exit $rc); nothing copied"; exit $rc; }
n=0
for f in "$IIT_DOCS"/*_"$VER".docx; do
  [ -f "$f" ] || continue
  cp -n "$f" "$DRAFTS/" && [ -f "$DRAFTS/$(basename "$f")" ] && cmp -s "$f" "$DRAFTS/$(basename "$f")" \
    && { echo "copied to $DRAFTS/$(basename "$f")"; n=$((n+1)); } || { echo "COPY FAILED for $f"; exit 3; }
done
[ $n -eq 1 ] || { echo "expected exactly one new document for $VER, found $n"; exit 3; }

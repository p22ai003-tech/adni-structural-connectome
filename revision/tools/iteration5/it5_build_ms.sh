#!/bin/bash
# Iteration 5 manuscript: Cerebral_Cortex_Manuscript_ADNI_Connectome_<version>.docx from Sir's untouched _4, on the labels-at-scan
# re-run of Phases 1-5 (iteration-5 copy of tools/iteration4/it4_build_ms.sh; only the scripts and the edit-list names change).
#   run through run_it5_chain.sh: tools/iteration5/run_it5_chain.sh it5_build_ms.sh <version>
#   work copy of _4 -> tools/phase7/p7_numbers.py (unchanged; writes $IIT_P7/numbers.json in the iteration-5 folder)
#   -> it5_ms_text.py ($IIT_P7/ops_it5.json, $IIT_P7/ms_post_it5.json) -> docx_edit.py -> it5_ms_post.py -> publish
set -euo pipefail
U=/home/ec2-user/exp/docs/iit_dipanjan; T=$U/tools; PY=$T/.venv/bin/python
. "$T/chain_lib.sh"
chain_env build_ms_it5
: "${IIT_P7:?IIT_P7 must be set by run_it5_chain.sh}"
STEM=Cerebral_Cortex_Manuscript_ADNI_Connectome
WORK=$($PY -I $T/iit_chain.py work-copy "$U/${STEM}_4.docx" "$STEM")
/home/ec2-user/exp/.venv_connectome_app/bin/python -I $T/phase7/p7_numbers.py > /dev/null
$PY -I $T/iteration5/it5_ms_text.py
$PY -I $T/docx_edit.py "$WORK" "$IIT_P7/ops_it5.json" | grep -E "FAIL|ops:" || true
$PY -I $T/iteration5/it5_ms_post.py "$WORK"
$PY -I $T/iit_chain.py publish "$WORK" "$STEM"

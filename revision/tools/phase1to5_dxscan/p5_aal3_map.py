"""run_phase5.sh step 0 (inline in iteration 4): the AAL3 node -> network map of this chain, from its tree. Label-free.
  python p5_aal3_map.py <analysis tree> <out csv>"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p15_guard as G
import pandas as pd
G.mode(); G.check_out(sys.argv[2])
m = pd.read_csv(f"{sys.argv[1]}/19_network_analysis/network_mapping_used.csv")
pd.DataFrame({"node": m.matrix_idx, "network": m.functional_network}).to_csv(sys.argv[2], index=False)

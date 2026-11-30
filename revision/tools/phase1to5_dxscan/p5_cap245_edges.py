"""run_cap245.sh (inline in iteration 4): the edge cache without edges at the 250-mm tracking limit (>= 245 mm). Label-free.
  python p5_cap245_edges.py <edges npz in> <edges npz out>"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p15_guard as G
import numpy as np
G.mode(); G.check_out(sys.argv[2])
E = dict(np.load(sys.argv[1], allow_pickle=True)); cap = E["len"] >= 245
for k in ("len", "fd", "count", "fa", "md", "rd", "ad"): E[k] = np.where(cap, np.nan, E[k]).astype(np.float32)
np.savez_compressed(sys.argv[2], **E); print("edges removed:", int(cap.sum()))

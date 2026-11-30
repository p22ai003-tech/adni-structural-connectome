"""Shared settings of the B2 independent re-analysis (iteration 6).

Written from SPEC_B2.md/.json and the Phase 1 / recipe definitions only (p1_engine.adjust/effects, p1_features.networks,
p1_audit.mask_values, rv4_subject.s7_qc for the edge-mean rule); the B2 run code (b2_*.py) and the B2 analysis outputs were
not read. Nothing written by this check carries a participant identifier: sessions are referred to by their position in
the sorted session list, rebuilt at run time from units_b2.csv.
"""
import os

for _k, _v in {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}.items():
    os.environ.setdefault(_k, _v)
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"; OUT.mkdir(exist_ok=True)
B2 = Path("/data/derivatives/recipe_v4/iteration6_csf")
WORK = B2 / "work"
P1 = Path("/data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/scan/phase1")
KEPT = Path("/data/derivatives/recipe_v4/cohort/work")
MAPPING = Path("/home/ec2-user/exp/atlas/AAL/AAL3_network_mapping.csv")
ANTS = "/home/ec2-user/exp/.envs/ants-2.6.5/bin"; MR = "/home/ec2-user/mrtrix3/bin"
WORKERS = int(os.environ.get("CHK_WORKERS", 40))
NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar"]
MEAS = ["FA", "MD", "RD", "AxD"]; MKEY = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}
VARIANTS = ["a", "ann", "b"]
CONTRASTS = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]
COVS = ["age", "female", "education"]
N_NODES = 154
FREE_WATER = 3.0e-3


def sessions():
    """sorted session names with group, covariates and vendor, in Phase 1's primary-sample definition (names stay in memory)."""
    u = sorted(pd.read_csv(B2 / "units_b2.csv").unit)
    cov = pd.read_csv(P1 / "covariates.csv").set_index("subject_id")
    qc = pd.read_csv(P1 / "qc.csv", index_col=0).reindex(cov.index)
    prim = cov[(cov.phase == "ADNI-3") & (qc.qc_fail == 0) & cov.group.isin(["CN", "MCI", "AD"]) & cov[COVS].notna().all(1)].copy()
    prim["unit"] = prim.index + "_I" + prim.image_id.astype(str)
    prim = prim.set_index("unit").reindex(u)
    assert prim.group.notna().all() and len(prim) == 589
    return u, prim[["group", "vendor"] + COVS].reset_index(drop=True)


def net_of_nodes():
    mp = pd.read_csv(MAPPING)
    d = dict(zip(mp.matrix_idx.astype(int), mp.functional_network))
    return np.array([d.get(k + 1) for k in range(166)], dtype=object)

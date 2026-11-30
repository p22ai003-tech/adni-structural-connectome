"""Shared settings of the A5 / B1 independent re-analysis (iteration 6).

Written from SPEC_A5.md / SPEC_B1.md and the Phase 1 / Phase 2 / Phase 4 engine definitions only; the A5 and B1 run code
was not read while this code was written. Import this module before numpy: it sets one thread per process and the scan
run's numerical environment (as both specs do), so that ridge / BLAS results can be compared bit for bit.
"""
import os

ENV = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
       "NPY_DISABLE_CPU_FEATURES": "AVX512F AVX512CD AVX512_KNL AVX512_KNM AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL",
       "OPENBLAS_CORETYPE": "ZEN"}
for _k, _v in ENV.items():
    os.environ.setdefault(_k, _v)

from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
CH = Path("/data/derivatives/recipe_v4/chains/act10m_r2")
SCAN = CH / "phase1to5_dxscan" / "scan"
P1 = SCAN / "phase1"
P2 = SCAN / "phase2"
P4 = SCAN / "phase4"
RUN_A5 = CH / "iteration6" / "A5" / "run"
RUN_B1 = CH / "iteration6" / "B1" / "run"
WORKERS = int(os.environ.get("CHK_WORKERS", 48))     # the check's CPU share (48 vCPU, nice 10)

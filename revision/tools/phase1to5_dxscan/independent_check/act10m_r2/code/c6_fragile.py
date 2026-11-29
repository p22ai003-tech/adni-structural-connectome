"""Check 6: decisions at thresholds. For every row whose answer changed, the deciding number of the scan run (and of
iteration 4): Phase 1 q (single effects) or the SR-LR interval; Phase 2 slope permutation p or the short-long interval;
Phase 3 p; Phase 4 interval (lower bound for 'above zero', upper for 'below zero'); Phase 5 q / interval / slope p.
Fragile = p or q within [0.04, 0.06], or an interval bound within 0.005 of zero. Aggregate output only (finding names)."""
import re, sys
from pathlib import Path
import pandas as pd

C = Path("/data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/comparison")
NUM = r"([−+-]?\d+\.\d+|\d+e[−-]\d+)"
fl = lambda s: float(s.replace("−", "-"))


def deciding(phase, finding, s):
    s = str(s)
    ci = re.search(r"\[" + NUM + r", " + NUM + r"\]", s)
    if phase == 1 or (phase == 5 and "key effect" in finding) or (phase == 5 and "cap 245" in finding and "slopes" not in finding):
        m = re.search(r"\(\s*" + NUM + r"\)", s)
        if "SR−LR" in finding or "SR−LR" in s:
            return ("ci", fl(ci.group(1)), fl(ci.group(2))) if ci else None
        return ("q", fl(m.group(1))) if m else None
    if phase in (2, 5):
        if ("slope" in finding or s.startswith("slope")) and ci:
            m = re.search(r"p " + NUM, s)
            return ("p", fl(m.group(1))) if m else None
        if ci:
            return ("ci", fl(ci.group(1)), fl(ci.group(2)))
        return None
    if phase == 3:
        m = re.search(r"p\(≥\) " + NUM, s) or re.search(r"\bp " + NUM, s)
        return ("p", fl(m.group(1))) if m else None
    if phase == 4:
        return ("ci", fl(ci.group(1)), fl(ci.group(2))) if ci else None


def fragile(d):
    if d is None:
        return False
    if d[0] in ("p", "q"):
        v = d[1]
        return 0.04 <= v <= 0.06 or (0.94 <= v <= 0.96 if d[0] == "p" else False)
    return min(abs(d[1]), abs(d[2])) <= 0.005


rows = []
for k in range(1, 6):
    df = pd.read_csv(C / f"phase{k}_comparison.csv")
    for _, r in df[df.answer_changed == "yes"].iterrows():
        di, ds = deciding(k, r.finding, r.iteration4_numbers), deciding(k, r.finding, r.scan_numbers)
        rows.append(dict(phase=k, sample=r["sample"], finding=r.finding, it4=di, scan=ds, fragile_it4=fragile(di), fragile_scan=fragile(ds)))
        if k == 4 and isinstance(r.get("scan_phcfix_numbers"), str):
            rows[-1]["fix"] = deciding(4, r.finding, r.scan_phcfix_numbers)
R = pd.DataFrame(rows)
print("changed rows:", len(R), "| deciding number parsed:", int(R.scan.notna().sum()))
print("fragile on the scan side:", int(R.fragile_scan.sum()), "| fragile on the iteration-4 side:", int(R.fragile_it4.sum()),
      "| either:", int((R.fragile_scan | R.fragile_it4).sum()))
for (k, smp), g in R.groupby(["phase", "sample"]):
    print(f"phase {k} {smp}: changed {len(g)}, fragile scan {int(g.fragile_scan.sum())}, fragile it4 {int(g.fragile_it4.sum())}, either {int((g.fragile_scan | g.fragile_it4).sum())}")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
sel = R[R.fragile_scan | R.fragile_it4]
print(sel[["phase", "sample", "finding", "it4", "scan"]].to_string(index=False))
print("unparsed:", R[R.scan.isna()][["phase", "finding"]].to_string(index=False))

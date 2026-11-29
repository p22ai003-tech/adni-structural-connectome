"""Step 2: reproduce the ORIGINAL thesis Appendix A tables (n = 530) from their original inputs, cell for cell.

Original inputs: the published analysis tree /data/derivatives/qc/analysis_cohort (mixed-route connectomes, ADNI enrolment
groups, pooled 530), read by the unchanged reader connectome_dashboard_core/network_ranked.py::_build, then rendered with
the web page's display rules (appx_common: LrSrAnalysisPage.tsx RankedGroupBlock + api.ts formatNumber). Compared with the
tables of the thesis (the user's reviewed iteration-5 copy, the 25 Oct reviewed copy) and of the supplementary file
Supplementary_Tables_S5-S22_Ranked_Matrices.docx.

Writes (new folder only) <out>/reproduction_original/: report.json, mismatches.csv, cells.csv, README.md.
  nice -n 15 /home/ec2-user/exp/.venv_connectome_app/bin/python -I repro_original.py [--out DIR]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/home/ec2-user/exp")
import appx_common as C                                         # noqa: E402
import legacy_reader                                             # noqa: E402
from connectome_dashboard_core import network_ranked as NR       # noqa: E402

ORIG_TREE = Path("/data/derivatives/qc/analysis_cohort")
DOCS = Path("/home/ec2-user/exp/docs/iit_dipanjan")
TARGETS = {
    "thesis_it5_reviewed": DOCS / "iteration_5_Reviewed/iit_2_21_Sep_26_reviewed_rebuilt_it5.docx",
    "thesis_25oct_reviewed": DOCS / "iit_2_21_Sep_26_reviewed.docx",
    "supplement_S5_S22": DOCS / "Supplementary_Tables_S5-S22_Ranked_Matrices.docx",
}
OUT_DEFAULT = Path("/data/derivatives/recipe_v4/chains/act10m_r2/iteration5_latest/appendixA")
CONTRAST_ORDER = ("cn_ad", "cn_mci", "mci_ad")
GROUP_ORDER = ("all", "range", "exception_measures")


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# The section-17 node-level file was rewritten on 18 Sep 2026 with corrected ROI names (same numbers); the version on
# disk before that, kept by the rewrite as <file>.stale_lut.bak, is the one the August reader joined on 'atlas_label'.
NODE_FILE = "17_edr_exceptions/edr_exception_node_level_fd_sum_len_mean.csv"
VARIANTS = {   # reader state -> (L1 direction from means, L2 atlas-label join of the exception columns, node file)
    "current": (False, False, "current"),
    "L2_aug": (False, True, "aug"),
    "L1_L2_aug": (True, True, "aug"),
    "L1": (True, False, "current"),
}


def aug_root(work: Path) -> Path:
    """A reader root of symlinks: the published tree, with the node-level file as it was until 18 Sep (the .bak)."""
    root = work / "_reader_root_until_18sep"
    for rel in ("19_network_analysis/network_mapping_used.csv",
                "19_network_analysis/functional/network_graph_stats.csv",
                "19_network_analysis/functional/network_microstructure_stats.csv",
                "19_network_analysis/functional/network_coupling_stats.csv",
                "19_network_analysis/functional/network_range_restricted_stats.csv",
                "19_network_analysis/functional/network_exception_measures_stats.csv",
                "19_network_analysis/functional/network_exception_range_stats.csv"):
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).symlink_to(ORIG_TREE / rel)
    (root / NODE_FILE).parent.mkdir(parents=True, exist_ok=True)
    (root / NODE_FILE).symlink_to(ORIG_TREE / (NODE_FILE + ".stale_lut.bak"))
    return root


def reproduce(variant: str = "current", aug: Path | None = None) -> dict:
    """{(group, contrast): {'matrix': rows, 'signals_shown': rows, 'signals_all': rows}} from the original tree."""
    l1, l2, node = VARIANTS[variant]
    settings = SimpleNamespace(analysis_root=ORIG_TREE if node == "current" else aug)
    out = {}
    for con in CONTRAST_ORDER:
        with legacy_reader.legacy(direction=l1, label_join=l2):
            payload = NR._build(settings, con)
        first, second = C.CONTRASTS[con]
        groups = {g["key"]: g for g in payload["groups"]}
        for gk in GROUP_ORDER:
            g = groups[gk]
            shown = C.GROUPS[gk]["shown"]
            assert g["label"] == C.GROUPS[gk]["label"], g["label"]
            assert tuple(g["measures"]) == C.GROUPS[gk]["reader"], g["measures"]
            out[(gk, con)] = dict(
                matrix=C.matrix_rows(g["cells"], C.NETWORKS10, shown, legacy_null=True),
                signals_shown=[C.signal_text(r) for r in C.signal_rows(g["cells"], first, second, measures=shown)],
                signals_all=[C.signal_text(r) for r in C.signal_rows(g["cells"], first, second, measures=None)],
                n_subjects=payload["n_subjects"],
            )
    return out


def locate(tables) -> dict:
    """Map the docx tables to (kind, group, contrast) by header and document order."""
    mats, sigs = [], []
    for i, t in enumerate(tables):
        head = [c["plain"] or c["text"] for c in t[0]]
        for gk in GROUP_ORDER:
            if head == ["Network", *C.GROUPS[gk]["shown"], "Top-3 count"]:
                mats.append((i, gk))
        if head[:3] == ["Rank", "Network", "Measure"] and len(head) == 6:
            sigs.append((i, head[3][len("Direction ("):-1]))
    found = {}
    by_group = {gk: [i for i, g in mats if g == gk] for gk in GROUP_ORDER}
    for gk, idx in by_group.items():
        assert len(idx) == 3, (gk, idx)
        for i, con in zip(idx, CONTRAST_ORDER):
            found[("matrix", gk, con)] = i
    assert len(sigs) == 9, sigs
    for k, (i, lab) in enumerate(sigs):
        gk = GROUP_ORDER[k // 3]
        con = CONTRAST_ORDER[k % 3]
        assert lab == "-".join(C.CONTRASTS[con]), (lab, con)
        found[("signals", gk, con)] = i
    return found


def compare(rep: dict, name: str, path: Path) -> tuple[list[dict], dict]:
    tables = C.docx_tables(path)
    where = locate(tables)
    rows, summary = [], {}
    for (kind, gk, con), ti in sorted(where.items(), key=lambda kv: kv[1]):
        t = tables[ti]
        key = f"{kind}:{gk}:{con}"
        n = ok = ok_any = 0
        if kind == "matrix":
            shown = C.GROUPS[gk]["shown"]
            cols = list(shown) + ["Top-3 count"]
            mrows = rep[(gk, con)]["matrix"]
            assert [r[0]["text"] for r in t[1:]] == list(C.NETWORKS10), [r[0]["text"] for r in t[1:]]
            for r_doc, r_rep in zip(t[1:], mrows):
                for col, cell in zip(cols, r_doc[1:]):
                    want = str(r_rep[col])
                    n += 1
                    hit = cell["nonred"] == want
                    hit_any = hit or cell["text"] == want or cell["plain"] == want or cell["struck"] == want
                    ok += hit
                    ok_any += hit_any
                    yellow_doc = cell["fill"].upper() == "FFFF00"
                    yellow_rep = bool(r_rep["_top"].get(col, False))
                    rows.append(dict(document=name, docx_table=ti + 1, table=key, row=r_rep["Network"], column=col,
                                     reproduced=want, thesis_nonred=cell["nonred"], thesis_text=cell["text"],
                                     thesis_red=cell["red"], match=hit, match_any_layer=hit_any,
                                     yellow_thesis=yellow_doc if col != "Top-3 count" else None,
                                     yellow_reproduced=yellow_rep if col != "Top-3 count" else None))
        else:
            body = t[1:]
            for variant in ("signals_shown", "signals_all"):
                srows = rep[(gk, con)][variant][:len(body)]
                v_ok = sum(all(c["nonred"] == w for c, w in zip(rd, rr)) for rd, rr in zip(body, srows))
                summary.setdefault(key, {})[f"rows_matching_{variant}"] = f"{v_ok}/{len(body)}"
            srows = rep[(gk, con)]["signals_all"][:len(body)]
            for k, (rd, rr) in enumerate(zip(body, srows), start=1):
                for col, cell, want in zip([c["text"] for c in t[0]], rd, rr):
                    n += 1
                    hit = cell["nonred"] == want
                    ok += hit
                    ok_any += hit
                    rows.append(dict(document=name, docx_table=ti + 1, table=key, row=k, column=col, reproduced=want,
                                     thesis_nonred=cell["nonred"], thesis_text=cell["text"], thesis_red=cell["red"],
                                     match=hit, match_any_layer=hit, yellow_thesis=cell["fill"].upper() == "FFFF00",
                                     yellow_reproduced=k <= C.TOP_N))
        summary.setdefault(key, {}).update(docx_table=ti + 1, cells=n, exact=ok, exact_any_layer=ok_any)
    return rows, summary


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT_DEFAULT)
    a = ap.parse_args()
    out = a.out / "reproduction_original"
    if out.exists():
        raise SystemExit(f"REFUSED: {out} exists (new folders only)")
    out.mkdir(parents=True)
    import shutil
    import tempfile
    tmp = Path(tempfile.mkdtemp(prefix="appxA_reader_"))   # symlinks into the published tree: never left in the output
    try:
        aug = aug_root(tmp)
        reps = {v: reproduce(v, aug) for v in VARIANTS}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    all_rows, report = [], {"inputs": {}, "variants": {}, "n_subjects_reader": None}
    report["n_subjects_reader"] = reps["current"][("all", "cn_ad")]["n_subjects"]
    for f in ("19_network_analysis/functional/network_graph_stats.csv",
              "19_network_analysis/functional/network_microstructure_stats.csv",
              "19_network_analysis/functional/network_coupling_stats.csv",
              "19_network_analysis/functional/network_range_restricted_stats.csv",
              "19_network_analysis/functional/network_exception_measures_stats.csv",
              "19_network_analysis/network_mapping_used.csv",
              "17_edr_exceptions/edr_exception_node_level_fd_sum_len_mean.csv",
              "17_edr_exceptions/edr_exception_node_level_fd_sum_len_mean.csv.stale_lut.bak"):
        report["inputs"][f] = sha(ORIG_TREE / f)
    report["code"] = {p: sha(Path("/home/ec2-user/exp") / p) for p in (
        "connectome_dashboard_core/network_ranked.py", "apps/connectome_web/src/pages/LrSrAnalysisPage.tsx",
        "apps/connectome_web/src/api.ts", "apps/connectome_web/src/components/DataTable.tsx")}
    for f in ("appx_common.py", "legacy_reader.py", "repro_original.py"):
        report["code"][f"tools/thesis_appendixA/{f}"] = sha(HERE / f)
    report["documents"] = {name: sha(path) for name, path in TARGETS.items()}
    for v, rep in reps.items():
        report["variants"][v] = {"L1_direction_from_means": VARIANTS[v][0], "L2_atlas_label_join": VARIANTS[v][1],
                                 "node_level_file": VARIANTS[v][2]}
        for name, path in TARGETS.items():
            rows, summ = compare(rep, name, path)
            for r in rows:
                r["variant"] = v
            all_rows += rows
            report["variants"][v][name] = dict(tables=summ, cells=sum(s["cells"] for s in summ.values()),
                                               exact=sum(s["exact"] for s in summ.values()),
                                               exact_any_layer=sum(s["exact_any_layer"] for s in summ.values()))
    df = pd.DataFrame(all_rows)
    for col in ("reproduced", "thesis_nonred", "thesis_text"):
        for v in df[col].astype(str):
            C.assert_no_identifiers(v, "reproduction cells")
    df.to_csv(out / "cells.csv", index=False)
    # the reader state that produced the thesis: Table 13 = L1 + L2 (the August single-contrast page), the rest = L2
    final = df[((df.table == "matrix:all:cn_ad") & (df.variant == "L1_L2_aug"))
               | ((df.table != "matrix:all:cn_ad") & (df.variant == "L2_aug"))]
    bad = ~final["match"].astype(bool) | (final["yellow_thesis"].notna()
                                          & (final["yellow_thesis"] != final["yellow_reproduced"]))
    final[bad].to_csv(out / "mismatches.csv", index=False)
    report["final_state"] = {
        "rule": "Table 13 (matrix:all:cn_ad) with L1_L2_aug, every other table with L2_aug",
        "per_document": {name: dict(cells=int((final.document == name).sum()),
                                    exact_text_and_yellow=int(((final.document == name) & ~bad).sum()))
                         for name in TARGETS},
        "unreproduced": final[bad][["document", "table", "row", "column", "reproduced", "thesis_nonred"]]
        .to_dict(orient="records")}
    report["mismatch_rows"] = int(bad.sum())
    print("final state:", json.dumps(report["final_state"]["per_document"]), "unreproduced rows:", int(bad.sum()))
    (out / "report.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    for v in VARIANTS:
        print("##", v, {n: f"{report['variants'][v][n]['exact']}/{report['variants'][v][n]['cells']}" for n in TARGETS})
    for name in TARGETS:
        print("== per table, exact cells by reader state /", name)
        for key in report["variants"]["current"][name]["tables"]:
            print(f"  {key:34s}" + "".join(
                f" {v}={report['variants'][v][name]['tables'][key]['exact']}/"
                f"{report['variants'][v][name]['tables'][key]['cells']}" for v in VARIANTS))
    print("mismatch rows written:", len(mm))
    return 0


if __name__ == "__main__":
    sys.exit(main())

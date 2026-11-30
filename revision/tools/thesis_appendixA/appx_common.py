"""Shared pieces of the thesis Appendix A ("Ranked connectome metric tables") rebuild.

The original tables were produced in three layers, and this module re-states the two display layers exactly:

  1. statistics files of the analysis tree
       19_network_analysis/functional/network_{graph,microstructure,coupling}_stats.csv
           connectome_analysis/analysis_network.py (_metric_group_stats -> analysis_stats.pairwise_robust_tests)
       19_network_analysis/functional/network_range_restricted_stats.csv, network_exception_measures_stats.csv
           hcp_analysis/build_range_restricted_networks.py (group_stats)
       17_edr_exceptions/edr_exception_node_level_fd_sum_len_mean.csv -> Exc-burden / Exc-strength
           connectome_dashboard_core/network_ranked.py (_exception_network_stats)
  2. connectome_dashboard_core/network_ranked.py::_build(settings, contrast): ranks every network within each measure by
     |Cliff's delta| of the contrast, direction from the sign of delta, q = the stats file's <contrast>_bm_q
  3. the web page apps/connectome_web/src/pages/LrSrAnalysisPage.tsx (RankedGroupBlock) and
     apps/connectome_web/src/components/DataTable.tsx + src/api.ts (formatNumber): the cell text, the Top-3 count, the
     yellow cells and the 'Significant signals' list; the thesis shows the first 10 rows of that list.

Layer 3 is JavaScript; the functions below reproduce its number formatting (toFixed, toExponential, toLocaleString with
maximumFractionDigits) on the exact binary value of each double, as ECMA-262 / ECMA-402 define it (round half up on the
magnitude), so that the strings are the strings the page printed.
"""
from __future__ import annotations

import math
import re
import zipfile
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

NETWORKS10 = ("Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic",
              "Frontoparietal", "DMN", "Subcortical", "Cerebellar", "Brainstem")
CONTRASTS = {"cn_ad": ("CN", "AD"), "cn_mci": ("CN", "MCI"), "mci_ad": ("MCI", "AD")}
TOP_N = 3
TOP_ROWS = 10          # the thesis prints the first 10 rows of each 'Significant signals' list

# group key -> (label, measures shown in the thesis, measures of the reader's group)
GROUP_A_MEASURES = ("Nodal-eff", "Strength", "FA", "MD", "RD", "AxD", "Coupling", "Exc-burden", "Exc-strength")
RANGE_ALL = tuple(f"{r}-{m}" for r in ("SR", "LR") for m in ("Strength", "Degree", "FA", "MD", "RD", "AxD"))
RANGE_SHOWN = tuple(f"{r}-{m}" for r in ("SR", "LR") for m in ("FA", "MD", "RD", "AxD"))
EXC_ALL = tuple(f"{r}exc-{m}" for r in ("SR", "LR") for m in ("Strength", "Degree", "FA", "MD", "RD", "AxD"))
EXC_SHOWN = tuple(f"{r}exc-{m}" for r in ("SR", "LR") for m in ("FA", "MD", "RD", "AxD"))
GROUPS = {
    "all": dict(label="A · Whole connectome (all edges)", shown=GROUP_A_MEASURES, reader=GROUP_A_MEASURES),
    "range": dict(label="B · SR / LR tracts only", shown=RANGE_SHOWN, reader=RANGE_ALL),
    "exception_measures": dict(label="C · SR / LR EDR exceptions only", shown=EXC_SHOWN, reader=EXC_ALL),
}


# ------------------------------------------------------------------------------------------------ JS number formatting
def _exact(x: float) -> Decimal:
    return Decimal(float(x))          # the exact binary value of the double


def js_to_fixed(x: float, f: int) -> str:
    """Number.prototype.toFixed(f) for finite |x| < 1e21."""
    sign = "-" if x < 0 else ""
    d = abs(_exact(x)).quantize(Decimal(1).scaleb(-f), rounding=ROUND_HALF_UP)
    s = f"{d:.{f}f}"
    if sign and float(d) == 0.0:
        sign = "-" if x < 0 else ""   # (-0.0004).toFixed(3) is "-0.000"
    return sign + s


def js_to_exponential(x: float, f: int) -> str:
    """Number.prototype.toExponential(f) for finite non-zero x."""
    sign = "-" if x < 0 else ""
    d = abs(_exact(x))
    e = d.adjusted()
    m = d.scaleb(-e).quantize(Decimal(1).scaleb(-f), rounding=ROUND_HALF_UP)
    if m >= 10:
        e += 1
        m = d.scaleb(-e).quantize(Decimal(1).scaleb(-f), rounding=ROUND_HALF_UP)
    return f"{sign}{m:.{f}f}e{'+' if e >= 0 else '-'}{abs(e)}"


def js_locale_max_frac(x: float, digits: int) -> str:
    """Number.prototype.toLocaleString(undefined /* en-US here */, {maximumFractionDigits: digits})."""
    neg = x < 0 or (x == 0 and math.copysign(1.0, x) < 0)
    d = abs(_exact(x)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)
    s = f"{d:.{digits}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    whole, _, frac = s.partition(".")
    whole = f"{int(whole):,}"
    s = whole + ("." + frac if frac else "")
    return ("-" if neg else "") + s


def format_number(value, digits: int = 3) -> str:
    """apps/connectome_web/src/api.ts formatNumber (DataTable calls it with digits = 4)."""
    if value is None or value == "":
        return "NA"
    number = float(value)
    if not math.isfinite(number):
        return "NaN" if math.isnan(number) else ("Infinity" if number > 0 else "-Infinity")
    if abs(number) >= 100_000:
        return js_locale_max_frac(number, 0)
    if 0 < abs(number) < 0.001:
        return js_to_exponential(number, 2)
    return js_locale_max_frac(number, digits)


def is_real(q) -> bool:
    return q is not None and isinstance(q, (int, float)) and math.isfinite(float(q))


def format_p_value(q) -> str:
    """LrSrAnalysisPage.tsx formatPValue."""
    if not is_real(q):
        return "—"
    return js_to_exponential(q, 1) if q < 0.001 else js_to_fixed(q, 3)


def significance_stars(q) -> str:
    if not is_real(q):
        return "ns"
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return "ns"


def json_num(v):
    """What the API's JSON carries: NaN / inf become null."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


# ------------------------------------------------------------------------------------------------ TSX table logic
def matrix_rows(cells: list[dict], networks, measures, legacy_null: bool = True) -> list[dict]:
    """RankedGroupBlock's matrixRows: cell text per measure and the Top-3 count.

    legacy_null=True keeps the page's behaviour exactly: a cell that exists but has no estimate (rank null, e.g.
    coupling in a network with fewer than five regions) prints '#null ↑ ns q=—' and, because JavaScript evaluates
    null <= 3 as true, adds one to the Top-3 count. legacy_null=False prints '—' and does not count it.
    """
    by = {(c["network"], c["measure"]): c for c in cells}
    rows = []
    for net in networks:
        row = {"Network": net, "_top": {}}
        top = 0
        for m in measures:
            c = by.get((net, m))
            if c is None or not c.get("available"):
                row[m] = "—"
                row["_top"][m] = False
                continue
            rank = c.get("rank")
            q = json_num(c.get("bm_q"))
            if rank is None and not legacy_null:
                row[m] = "—"
                row["_top"][m] = False
                continue
            arrow = {"down": "↓", "none": "="}.get(c.get("direction"), "↑")   # 'none' (delta exactly 0): new tables only
            row[m] = f"#{'null' if rank is None else rank} {arrow} {significance_stars(q)} q={format_p_value(q)}"
            counts = (rank is None) or (rank <= TOP_N)          # JS: null <= 3 is true
            if counts:
                top += 1
            row["_top"][m] = rank is not None and rank <= TOP_N  # the yellow cell needs a digit after '#'
        row["Top-3 count"] = top
        rows.append(row)
    return rows


def signal_rows(cells: list[dict], first: str, second: str, measures=None, top: int | None = TOP_ROWS,
                sep: str = "-") -> list[dict]:
    """RankedGroupBlock's headlineRows ('Significant signals'), stable-sorted by |delta| descending, first `top` rows.
    sep joins the contrast label in the headers ('-' as the page; the new tables use an en dash)."""
    keep = [c for c in cells if c.get("available") and c.get("significant")
            and (measures is None or c["measure"] in measures)]
    keep = sorted(keep, key=lambda c: -abs(json_num(c.get("cliffs_delta")) or 0.0))   # Python sort is stable, as JS
    con = f"{first}{sep}{second}"
    out = []
    for i, c in enumerate(keep, start=1):
        d = c.get("direction")
        out.append({
            "Rank": i, "Network": c["network"], "Measure": c["measure"],
            f"Direction ({con})": (f"↓ lower in {second}" if d == "down" else
                                   "= no difference" if d == "none" else f"↑ higher in {second}"),
            f"Cliff's δ ({con})": json_num(c.get("cliffs_delta")),
            "q (BH-FDR)": json_num(c.get("bm_q")),
        })
    return out[:top] if top else out


def signal_text(row: dict) -> list[str]:
    """DataTable rendering of one signals row (numbers through formatNumber(v, 4))."""
    out = []
    for v in row.values():
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            out.append(format_number(v, 4))
        elif v is None:
            out.append("NA")
        else:
            out.append(str(v))
    return out


# ------------------------------------------------------------------------------------------------ docx tables
W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
NS = {"w": W}


def _q(t):
    return "{%s}%s" % (W, t)


def docx_tables(path: Path) -> list[list[list[dict]]]:
    """Every body table as rows of cells; a cell = {'text', 'struck', 'red', 'plain', 'fill', 'bold'}.

    text = every run; struck = runs with w:strike; red = runs coloured FF0000 (the revision's inserted text);
    plain = text minus struck and red runs (what the cell said before the revision edits, when the edit replaced
    a struck value with a red one, is struck + plain)."""
    from lxml import etree
    z = zipfile.ZipFile(path)
    doc = etree.fromstring(z.read("word/document.xml"))
    body = doc.find("w:body", NS)
    out = []
    for t in body.findall("w:tbl", NS):
        rows = []
        for tr in t.findall("w:tr", NS):
            cells = []
            for tc in tr.findall("w:tc", NS):
                shd = tc.find("w:tcPr/w:shd", NS)
                fill = shd.get(_q("fill")) if shd is not None else ""
                txt, struck, red, plain, nonred, bold = [], [], [], [], [], False
                for r in tc.findall(".//w:r", NS):
                    s = "".join(x.text or "" for x in r.findall("w:t", NS))
                    if not s:
                        continue
                    rpr = r.find("w:rPr", NS)
                    is_s = is_r = False
                    if rpr is not None:
                        st = rpr.find("w:strike", NS)
                        is_s = st is not None and st.get(_q("val")) not in ("0", "false")
                        c = rpr.find("w:color", NS)
                        is_r = c is not None and (c.get(_q("val")) or "").upper() == "FF0000"
                        bold = bold or rpr.find("w:b", NS) is not None
                    txt.append(s)
                    (struck if is_s else red if is_r else plain).append(s)
                    if not is_r:
                        nonred.append(s)
                cells.append(dict(text="".join(txt), struck="".join(struck), red="".join(red),
                                  plain="".join(plain), nonred="".join(nonred), fill=fill, bold=bold))
            rows.append(cells)
        out.append(rows)
    return out


def docx_paragraphs(path: Path) -> list[str]:
    from lxml import etree
    z = zipfile.ZipFile(path)
    doc = etree.fromstring(z.read("word/document.xml"))
    body = doc.find("w:body", NS)
    return ["".join(x.text or "" for x in p.iter(_q("t"))) for p in body.iter(_q("p"))]


ID_PATTERNS = (re.compile(r"\d{3}_S_\d{4}"), re.compile(r"\bI\d{6,7}\b"))


def assert_no_identifiers(text: str, where: str) -> None:
    for pat in ID_PATTERNS:
        if pat.search(text):
            raise SystemExit(f"REFUSED: identifier-like text in {where}")


def docx_table_style(path: Path, index_1based: int) -> dict:
    """Style facts of one thesis table, for cloning it: fills, font sizes (pt), bold columns, row count."""
    from lxml import etree
    z = zipfile.ZipFile(path)
    doc = etree.fromstring(z.read("word/document.xml"))
    t = doc.find("w:body", NS).findall("w:tbl", NS)[index_1based - 1]
    rows = t.findall("w:tr", NS)

    def cell_info(tc):
        shd = tc.find("w:tcPr/w:shd", NS)
        r = next((r for r in tc.findall(".//w:r", NS) if "".join(x.text or "" for x in r.findall("w:t", NS))), None)
        sz = bold = None
        if r is not None and r.find("w:rPr", NS) is not None:
            rp = r.find("w:rPr", NS)
            s = rp.find("w:sz", NS)
            sz = int(s.get(_q("val"))) / 2 if s is not None else None
            bold = rp.find("w:b", NS) is not None
        return dict(fill=(shd.get(_q("fill")) if shd is not None else None), size_pt=sz, bold=bold)

    head = [cell_info(tc) for tc in rows[0].findall("w:tc", NS)]
    body = [[cell_info(tc) for tc in tr.findall("w:tc", NS)] for tr in rows[1:]]
    return dict(docx_table_index=index_1based, n_rows_including_header=len(rows),
                header=dict(fill=head[0]["fill"], size_pt=head[0]["size_pt"], bold=head[0]["bold"]),
                body_size_pt=sorted({c["size_pt"] for r in body for c in r if c["size_pt"]}),
                first_column_bold=all(r[0]["bold"] for r in body if r and r[0]["bold"] is not None),
                last_column_bold=all(r[-1]["bold"] for r in body if r and r[-1]["bold"] is not None),
                fills_used=sorted({c["fill"] for r in body for c in r if c["fill"]}))

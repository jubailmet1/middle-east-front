#!/usr/bin/env python3
"""تقييم الكشف الآلي مقابل مراجع المحلل (ref_v1 من محرر المراجعة).

    python evaluate.py --refs refs/ [--cases docs/review/cases] [--tol 250] [--out report.md]

المقاييس موزونة بالطول (نسخة مبسطة من التحقق القائم على الكائنات في الأدبيات):
  POD = نسبة طول جبهات المحلل التي تقع ضمن tol كم من جبهة آلية من النوع نفسه
  SR  = نسبة طول الجبهات الآلية التي تقع ضمن tol كم من جبهة للمحلل من النوع نفسه  (FAR = 1 - SR)
  CSI = 1 / (1/POD + 1/SR - 1)
«ANY» يتجاهل النوع. تُجمع الأطوال عبر كل الحالات (pooled) ثم تُحسب النسب.
حالات «لا جبهات» تُسهم بأطوال الجبهات الآلية كإنذارات كاذبة.
"""
import argparse
import glob
import json
import math
import os

import numpy as np
from shapely.geometry import LineString, MultiPoint, Point
from shapely.ops import unary_union

KM = 111.195
TYPES = ("COLD", "WARM", "STNRY", "OCFNT")


def _xy(coords):
    return [(lon * KM * math.cos(math.radians(30)), lat * KM) for lon, lat in coords]


def _line(coords):
    return LineString(_xy(coords)) if len(coords) >= 2 else None


def _covered(a_lines, b_lines, tol):
    """(طول a الكلي، طول a الواقع ضمن tol من b) بالكم، بأخذ عينات كل ~5 كم."""
    total = covered = 0.0
    if not a_lines:
        return 0.0, 0.0
    b = unary_union(b_lines) if b_lines else None
    for ln in a_lines:
        L = ln.length
        total += L
        if b is None or L == 0:
            continue
        n = max(2, int(L / 5.0) + 1)
        d = np.linspace(0, L, n)
        hits = sum(b.distance(ln.interpolate(x)) <= tol for x in d)
        covered += L * hits / n
    return total, covered


def score(ref_fronts, pred_fronts, tol_km=250.0):
    """يعيد {type: dict(ref_len, ref_hit, pred_len, pred_hit)} لكل نوع + ANY."""
    res = {}
    for t in TYPES + ("ANY",):
        r = [_line(f["coords"]) for f in ref_fronts if t == "ANY" or f["type"] == t]
        p = [_line(f["coords"]) for f in pred_fronts if t == "ANY" or f["type"] == t]
        r = [x for x in r if x is not None and x.length > 0]
        p = [x for x in p if x is not None and x.length > 0]
        rl, rh = _covered(r, p, tol_km)
        pl, ph = _covered(p, r, tol_km)
        res[t] = dict(ref_len=rl, ref_hit=rh, pred_len=pl, pred_hit=ph)
    return res


def metrics(d):
    pod = d["ref_hit"] / d["ref_len"] if d["ref_len"] > 0 else float("nan")
    sr = d["pred_hit"] / d["pred_len"] if d["pred_len"] > 0 else float("nan")
    if pod > 0 and sr > 0:
        csi = 1.0 / (1.0 / pod + 1.0 / sr - 1.0)
    elif math.isnan(pod) or math.isnan(sr):
        csi = float("nan")
    else:
        csi = 0.0
    return pod, sr, csi


def pool(per_case):
    tot = {t: dict(ref_len=0.0, ref_hit=0.0, pred_len=0.0, pred_hit=0.0) for t in TYPES + ("ANY",)}
    for c in per_case:
        for t, d in c.items():
            for k, v in d.items():
                tot[t][k] += v
    return tot


def fmt(x):
    return "–" if x is None or (isinstance(x, float) and math.isnan(x)) else "%.2f" % x


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refs", default="refs", help="مجلد ملفات ref_*.json")
    ap.add_argument("--cases", default=os.path.join("docs", "review", "cases"))
    ap.add_argument("--field", default="fronts", choices=["fronts", "fronts_strict"],
                    help="أي كشف يُقيَّم: fronts (المسودة الحساسة) أو fronts_strict (المتحفظ)")
    ap.add_argument("--tol", type=float, default=250.0, help="هامش المطابقة (كم)")
    ap.add_argument("--out", help="يحفظ التقرير بصيغة Markdown")
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.refs, "ref_*.json")))
    per_case, rows, nofront_fa = [], [], []
    for fpath in files:
        ref = json.load(open(fpath, encoding="utf-8"))
        if not ref.get("reviewed"):
            continue
        cpath = os.path.join(a.cases, ref["case_id"] + ".json")
        if not os.path.exists(cpath):
            print("تخطي (لا توجد حالة آلية):", ref["case_id"])
            continue
        case = json.load(open(cpath, encoding="utf-8"))
        s = score(ref["fronts"], case[a.field] or [], a.tol)
        per_case.append(s)
        pod, sr, csi = metrics(s["ANY"])
        rows.append((ref["case_id"], ref.get("analyst", ""), len(ref["fronts"]),
                     len(case[a.field] or []), pod, sr, csi))
        if ref.get("no_fronts") and case[a.field] or []:
            nofront_fa.append(ref["case_id"])
    if not per_case:
        raise SystemExit("لا توجد مراجع معتمدة (reviewed=true) في %s" % a.refs)

    tot = pool(per_case)
    L = ["# تقرير التقييم", "", "- عدد الحالات المراجَعة: **%d**  ·  هامش المطابقة: **%d كم**  ·  المقاييس موزونة بالطول"
         % (len(per_case), a.tol), "", "## الإجمالي (pooled)", "",
         "| النوع | طول المرجع (كم) | طول الآلي (كم) | POD | SR | CSI |", "|---|---|---|---|---|---|"]
    for t in ("ANY",) + TYPES:
        d = tot[t]
        pod, sr, csi = metrics(d)
        L.append("| %s | %d | %d | %s | %s | %s |" % (t, d["ref_len"], d["pred_len"], fmt(pod), fmt(sr), fmt(csi)))
    L += ["", "## لكل حالة (كل الأنواع)", "", "| الحالة | المحلل | جبهات المحلل | جبهات آلية | POD | SR | CSI |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append("| %s | %s | %d | %d | %s | %s | %s |" % (r[0], r[1], r[2], r[3], fmt(r[4]), fmt(r[5]), fmt(r[6])))
    if nofront_fa:
        L += ["", "حالات اعتبرها المحلل بلا جبهات وأعطى الكشف الآلي فيها جبهات (إنذارات كاذبة كاملة): "
              + ", ".join(nofront_fa)]
    L += ["", "> ملاحظة: عدد الحالات الصغير يجعل الأرقام تقريبية؛ يُنصح بـ 30 حالة شتوية على الأقل ومحللين اثنين."]
    text = "\n".join(L)
    print(text)
    if a.out:
        open(a.out, "w", encoding="utf-8").write(text + "\n")


if __name__ == "__main__":
    main()

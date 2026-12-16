#!/usr/bin/env python3
"""تشغيل آلي: أحدث دورة GFS ⇒ بيانات العارض الواسع (docs/data) + أرشيف JSON + حالات المراجعة.

    python run_daily.py                       # أحدث دورة، الأوقات الافتراضية
    python run_daily.py --cycle 2026121500 --fhr 0 24

docs/data/ لا يُودَع في الفرع الرئيسي (يُدفع إلى فرع data المنفصل عبر الـ workflow) كي لا يتضخم
تاريخ المستودع. docs/index.html صفحة ثابتة تقرأ تلك البيانات.
"""
import argparse
import datetime as dt
import gzip
import json
import os

import pandas as pd

import fronts_core as fc
import viewdata as vd

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.join(HERE, "docs")
DATA = os.path.join(DOCS, "data")


def _dump(path, obj, gz=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    op = gzip.open if gz else open
    with op(path, "wt", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"), ensure_ascii=False)


def run(cycle, fhrs):
    if cycle is None:                                    # دورة واحدة لكل الأوقات
        cycle, _ = fc.get_field(fc.latest_cycle(), fhrs[0], tuple(dict.fromkeys((850,) + fc.UPPER)))
    steps, allr = [], []
    now = dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)
    for fhr in fhrs:
        an = fc.analyse_draft(cycle, fhr)
        case, view = fc.to_case(an), vd.to_view(an)
        allr.append((an, case))
        _dump(os.path.join(DATA, "latest_f%03d.json" % fhr), view)
        steps.append({"fhr": fhr, "valid": view["valid"], "file": "latest_f%03d.json" % fhr,
                      "local": (an.valid + dt.timedelta(hours=3)).strftime("%d/%m %H:%M"),
                      "nf": len(view["fronts"]), "nt": len(view["troughs"])})
        d = os.path.join(DOCS, "archive", an.cycle.strftime("%Y"), an.cycle.strftime("%m"))
        _dump(os.path.join(d, an.id + ".json.gz"), {k: v for k, v in case.items() if k != "isobars"}, gz=True)
        print("ok", an.id, "fronts", len(view["fronts"]), "troughs", len(view["troughs"]))
    best = min(allr, key=lambda x: abs((x[0].valid - now).total_seconds()))
    _dump(os.path.join(DATA, "latest_index.json"),
          {"cycle": cycle.strftime("%Y-%m-%d %HZ"), "default": best[0].fhr, "steps": steps})

    # حالات المراجعة (إطار الشرق الأوسط) — آخر 120 حالة
    cd = os.path.join(DOCS, "review", "cases")
    os.makedirs(cd, exist_ok=True)
    ip = os.path.join(cd, "index.json")
    items = {c["id"]: c for c in json.load(open(ip))["cases"]} if os.path.exists(ip) else {}
    for _an, c in allr:
        _dump(os.path.join(cd, c["id"] + ".json"), c)
        items[c["id"]] = {"id": c["id"], "valid": c["valid"], "n_fronts": len(c["fronts"]),
                          "label": "%s  %s  (%d جبهة آلية)" % (
                              c["valid"], "تحليل" if c["fhr"] == 0 else "+%dh" % c["fhr"], len(c["fronts"]))}
    keep = sorted(items.values(), key=lambda c: c["valid"], reverse=True)
    for c in keep[120:]:
        p = os.path.join(cd, c["id"] + ".json")
        if os.path.exists(p):
            os.remove(p)
    _dump(ip, {"cases": keep[:120]})


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cycle", help="YYYYMMDDHH (الافتراضي: الأحدث)")
    ap.add_argument("--fhr", type=int, nargs="+", default=[0, 6, 12, 24, 36, 48, 72])
    a = ap.parse_args()
    cyc = pd.to_datetime(a.cycle, format="%Y%m%d%H").to_pydatetime() if a.cycle else None
    run(cyc, a.fhr)


if __name__ == "__main__":
    main()

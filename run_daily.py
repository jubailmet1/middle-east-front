#!/usr/bin/env python3
"""تشغيل آلي: أحدث دورة GFS ⇒ docs/latest.png + docs/latest.json + أرشيف JSON مضغوط + docs/index.html.

    python run_daily.py                 # أحدث دورة
    python run_daily.py --cycle 2026121500 --fhr 0 24
"""
import argparse
import gzip
import json
import os

import matplotlib
matplotlib.use("Agg")
import pandas as pd

import fronts_core as fc
import plot_gfs_analysis as pg
import plot_me_fronts as pm

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.join(HERE, "docs")

PAGE = """<!doctype html><html lang="ar" dir="rtl"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>جبهات الشرق الأوسط (تجريبي)</title>
<style>body{font-family:system-ui,sans-serif;margin:0;background:#f4f5f7;color:#1f2937}
header{padding:14px 18px;background:#fff;border-bottom:1px solid #d9dde3}
h1{font-size:19px;margin:0 0 4px}main{padding:12px;max-width:1100px;margin:auto}
img{width:100%%;border:1px solid #cbd0d8;background:#fff}
.warn{background:#fff4d6;border:1px solid #e9c46a;padding:10px 12px;margin:10px 0;border-radius:6px;font-size:14px}
nav a{margin-inline-end:14px}select{font-size:15px;padding:4px}</style>
<header><h1>تحليل آلي للجبهات والضغط – الشرق الأوسط</h1>
<nav><a href="review/">محرر المراجعة</a><a href="https://github.com/jubailmet1/middle-east-front">المشروع</a></nav></header>
<main>
<div class="warn"><b>مسودة آلية حساسة بانتظار مراجعة المحلل:</b> قد تحوي جبهات كاذبة كثيرة عمداً كي لا تفوت جبهة حقيقية؛
المحلل يحذف الكاذب ويُبقي الصحيح من <a href="review/">محرر المراجعة</a>. تجريبي ولم يُقيَّم بعد.</div>
<p>النوع: <b>%(kind)s</b> · الدورة: <b>%(cyc)s</b> · الصلاحية: <b>%(valid)s</b> (%(local)s بتوقيت الرياض) · جبهات: %(nf)d · محاور: %(nt)d</p>
<p>الفترة: <select id="s"></select></p>
<img id="im" src="latest.png" alt="خريطة الجبهات الأحدث">
<p><small>المصدر: NOAA/NCEP GFS عبر NOMADS. الرخصة MIT.</small></p>
</main>
<script>
fetch("archive/index.json").then(r=>r.json()).then(a=>{const s=document.getElementById("s");
s.innerHTML=["latest.png"].map(()=>'<option value="latest.png">الأحدث</option>').join("")+
a.slice(0,60).map(x=>'<option value="archive/'+x.png+'">'+x.valid+'</option>').join("");
s.onchange=()=>document.getElementById("im").src=s.value}).catch(()=>{});
</script></html>
"""


def run(cycle, fhrs, png_archive=True):
    os.makedirs(os.path.join(DOCS, "archive"), exist_ok=True)
    countries, res = pm.load_countries()
    allr = []
    idx_path = os.path.join(DOCS, "archive", "index.json")
    index = json.load(open(idx_path))["items"] if os.path.exists(idx_path) else []
    for fhr in fhrs:
        if cycle is None:
            an = fc.analyse_draft(None, fhr)
        else:
            an = fc.analyse_draft(cycle, fhr)
        case = fc.to_case(an)
        d = os.path.join(DOCS, "archive", an.cycle.strftime("%Y"), an.cycle.strftime("%m"))
        os.makedirs(d, exist_ok=True)
        with gzip.open(os.path.join(d, an.id + ".json.gz"), "wt") as f:
            json.dump({k: v for k, v in case.items() if k != "isobars"}, f, separators=(",", ":"))
        png = "%s.png" % an.id
        out = os.path.join(DOCS, "archive", png)
        pg.render(an, an.fronts, out, "DRAFT sensitive fronts - pending analyst review", dpi=90, countries=countries, res=res)
        index = [i for i in index if i["id"] != an.id]
        index.append({"id": an.id, "valid": case["valid"], "png": png, "fhr": fhr,
                      "n_fronts": len(case["fronts"])})
        allr.append((an, case))
    index.sort(key=lambda i: i["valid"], reverse=True)
    # نحتفظ بآخر 40 صورة فقط لتجنّب تضخم المستودع (JSON المضغوط يبقى كله)
    for old in index[40:]:
        p = os.path.join(DOCS, "archive", old.get("png", ""))
        if old.get("png") and os.path.exists(p):
            os.remove(p)
        old.pop("png", None)
    with open(idx_path, "w") as f:
        json.dump({"items": index}, f, ensure_ascii=False)
    import datetime as _dt
    now = _dt.datetime.now(_dt.timezone.utc).replace(tzinfo=None)
    # الخريطة الرئيسية: أقرب وقت صلاحية إلى الآن (تحليل أو تنبؤ قصير من أحدث دورة)
    an, case = min(allr, key=lambda x: abs((x[0].valid - now).total_seconds()))
    pg.render(an, an.fronts, os.path.join(DOCS, "latest.png"), "DRAFT sensitive fronts - pending analyst review",
              dpi=110, countries=countries, res=res)
    with open(os.path.join(DOCS, "latest.json"), "w") as f:
        json.dump({k: v for k, v in case.items() if k != "isobars"}, f, separators=(",", ":"))
    with open(os.path.join(DOCS, "index.html"), "w", encoding="utf-8") as f:
        f.write(PAGE % dict(kind=("تحليل" if an.fhr == 0 else "تنبؤ +%dh" % an.fhr),
                            local=(an.valid + _dt.timedelta(hours=3)).strftime("%H:%M"), cyc=an.cycle.strftime("%Y-%m-%d %HZ"), valid=case["valid"],
                            nf=len(an.fronts), nt=len(an.troughs)))
    print("done", an.id, "fronts", len(an.fronts), "troughs", len(an.troughs))
    # حالة جديدة لمحرر المراجعة (يظل آخر 60 حالة)
    cd = os.path.join(DOCS, "review", "cases")
    os.makedirs(cd, exist_ok=True)
    with open(os.path.join(cd, case["id"] + ".json"), "w") as f:
        json.dump(case, f, separators=(",", ":"))
    ip = os.path.join(cd, "index.json")
    items = {c["id"]: c for c in json.load(open(ip))["cases"]} if os.path.exists(ip) else {}
    items[case["id"]] = {"id": case["id"], "valid": case["valid"], "n_fronts": len(case["fronts"]),
                         "label": "%s  (%d جبهة آلية)" % (case["valid"], len(case["fronts"]))}
    keep = sorted(items.values(), key=lambda c: c["valid"], reverse=True)
    for c in keep[60:]:
        p = os.path.join(cd, c["id"] + ".json")
        if os.path.exists(p):
            os.remove(p)
    with open(ip, "w") as f:
        json.dump({"cases": keep[:60]}, f, ensure_ascii=False, indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cycle", help="YYYYMMDDHH (الافتراضي: الأحدث)")
    ap.add_argument("--fhr", type=int, nargs="+", default=[0])
    a = ap.parse_args()
    cyc = pd.to_datetime(a.cycle, format="%Y%m%d%H").to_pydatetime() if a.cycle else None
    run(cyc, a.fhr)


if __name__ == "__main__":
    main()

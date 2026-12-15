#!/usr/bin/env python3
"""يولّد حالات JSON (كشف آلي + ضغط) لمحرر المراجعة والتقييم.

    python make_cases.py --start 2026-12-06 --end 2026-12-15 --hours 0,12
"""
import argparse
import datetime as dt
import json
import os

import fronts_core as fc

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start", required=True, help="YYYY-MM-DD")
    ap.add_argument("--end", required=True, help="YYYY-MM-DD (شامل)")
    ap.add_argument("--hours", default="0,12", help="ساعات الدورات، مثل 0,6,12,18")
    ap.add_argument("--fhr", type=int, default=0)
    ap.add_argument("--out", default=os.path.join(HERE, "docs", "review", "cases"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    d0 = dt.datetime.strptime(a.start, "%Y-%m-%d")
    d1 = dt.datetime.strptime(a.end, "%Y-%m-%d")
    hours = [int(h) for h in a.hours.split(",")]
    idx_path = os.path.join(a.out, "index.json")
    index = {}
    if os.path.exists(idx_path):
        index = {c["id"]: c for c in json.load(open(idx_path))["cases"]}
    d = d0
    while d <= d1:
        for h in hours:
            cyc = d.replace(hour=h)
            if cyc > dt.datetime.now(dt.timezone.utc).replace(tzinfo=None) - dt.timedelta(hours=5):
                continue
            try:
                an = fc.analyse_draft(cyc, a.fhr)
            except Exception as e:                       # الدورة غير متاحة على NOMADS
                print("skip", cyc, type(e).__name__, str(e)[:60])
                continue
            case = fc.to_case(an)
            with open(os.path.join(a.out, case["id"] + ".json"), "w") as f:
                json.dump(case, f, separators=(",", ":"))
            index[case["id"]] = {"id": case["id"], "valid": case["valid"],
                                 "n_fronts": len(case["fronts"]),
                                 "label": "%s  (%d جبهة آلية)" % (case["valid"], len(case["fronts"]))}
            print("ok", case["id"], len(case["fronts"]), "fronts")
        d += dt.timedelta(days=1)
    cases = sorted(index.values(), key=lambda c: c["valid"], reverse=True)
    with open(idx_path, "w") as f:
        json.dump({"cases": cases}, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()

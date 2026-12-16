#!/usr/bin/env python3
"""يولّد docs/review/base.json: خطوط السواحل والحدود (Natural Earth) لمحرر المراجعة."""
import json
import os
import sys

from shapely.geometry import MultiLineString, LineString, box

import plot_me_fronts as pm

WIDE = "--wide" in sys.argv
_args = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = _args[0] if _args else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "docs", "viewer_base.json" if WIDE else "review/base.json")


EXTRA = [("أوكرانيا", 31.5, 49.0), ("روسيا", 45.0, 57.0), ("بيلاروس", 28.0, 53.5), ("بولندا", 19.5, 52.0),
         ("رومانيا", 25.0, 45.8), ("بلغاريا", 25.2, 42.8), ("اليونان", 22.0, 39.5), ("جورجيا", 43.5, 42.0),
         ("أذربيجان", 47.8, 40.3), ("كازاخستان", 66.0, 48.5), ("أوزبكستان", 63.5, 41.8),
         ("طاجيكستان", 71.0, 38.7), ("إثيوبيا", 39.5, 8.8), ("الأردن", 36.7, 31.0),
         ("الإمارات", 54.5, 23.8), ("مولدوفا", 28.5, 47.2), ("الهند", 77.5, 23.0), ("الصين", 79.0, 40.0),
         ("البحر الأدرياتي", 15.5, 43.0), ("بحر آرال", 60.0, 45.0)]


def main():
    geoms, res = pm.load_countries()
    bx = box(-2, -7, 102, 67) if WIDE else box(0, -5, 90, 60)
    lines = []
    for g in geoms:
        for poly in (g.geoms if g.geom_type == "MultiPolygon" else [g]):
            for ring in [poly.exterior, *poly.interiors]:
                part = LineString(ring.coords).intersection(bx)
                for seg in (part.geoms if isinstance(part, MultiLineString) else [part]):
                    if seg.geom_type == "LineString" and len(seg.coords) > 1:
                        s = seg.simplify((0.04 if WIDE else 0.02) if res == "50m" else 0.04)
                        lines.append([[round(x, 2), round(y, 2)] for x, y in s.coords])
    land = []
    for g in geoms:
        for poly in (g.geoms if g.geom_type == "MultiPolygon" else [g]):
            c = poly.intersection(bx)
            for q in (c.geoms if hasattr(c, "geoms") else [c]):
                if q.geom_type != "Polygon" or q.is_empty:
                    continue
                q = q.simplify(0.04 if WIDE else 0.02)
                if q.is_empty or q.geom_type != "Polygon":
                    continue
                land.append([[[round(x, 2), round(y, 2)] for x, y in r.coords] for r in [q.exterior, *q.interiors]])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump({"res": res, "lines": lines, "land": land if WIDE else [],
                   "labels": [{"n": t, "lon": x, "lat": y, "k": "sea"} for t, x, y in pm.SEAS]
                             + [{"n": t, "lon": x, "lat": y, "k": "c"} for t, x, y in pm.COUNTRIES + (EXTRA if WIDE else [])]},
                  f, ensure_ascii=False, separators=(",", ":"))
    print("base", res, len(lines), "lines", os.path.getsize(OUT) // 1024, "KB")


if __name__ == "__main__":
    main()

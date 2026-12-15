#!/usr/bin/env python3
"""يولّد docs/review/base.json: خطوط السواحل والحدود (Natural Earth) لمحرر المراجعة."""
import json
import os
import sys

from shapely.geometry import MultiLineString, LineString, box

import plot_me_fronts as pm

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "docs", "review", "base.json")


def main():
    geoms, res = pm.load_countries()
    bx = box(0, -5, 90, 60)
    lines = []
    for g in geoms:
        for poly in (g.geoms if g.geom_type == "MultiPolygon" else [g]):
            for ring in [poly.exterior, *poly.interiors]:
                part = LineString(ring.coords).intersection(bx)
                for seg in (part.geoms if isinstance(part, MultiLineString) else [part]):
                    if seg.geom_type == "LineString" and len(seg.coords) > 1:
                        s = seg.simplify(0.02 if res == "50m" else 0.04)
                        lines.append([[round(x, 2), round(y, 2)] for x, y in s.coords])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump({"res": res, "lines": lines}, f, separators=(",", ":"))
    print("base", res, len(lines), "lines", os.path.getsize(OUT) // 1024, "KB")


if __name__ == "__main__":
    main()

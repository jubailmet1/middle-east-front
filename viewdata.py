"""بيانات العارض الواسع (view_v1): جبهات + مراكز + طبقات سطحية و850/500/300 هب."""
import contourpy
import numpy as np
from scipy.ndimage import gaussian_filter
from shapely.geometry import LineString, MultiLineString, box

import fronts_core as fc

WIDE = fc.WIDE


def _lines(lon, lat, f, interval, sigma_deg=0.5, simplify=0.08, pad=1.0, levels=None):
    step = float(abs(lon[1] - lon[0]))
    fs = gaussian_filter(np.asarray(f, float), sigma=sigma_deg / step, mode="nearest")
    gen = contourpy.contour_generator(lon, lat, fs)
    bx = box(WIDE[0] - pad, WIDE[2] - pad, WIDE[1] + pad, WIDE[3] + pad)
    if levels is None:
        levels = np.arange(np.floor(fs.min() / interval) * interval, fs.max() + interval, interval)
    out = []
    for lev in levels:
        for line in gen.lines(float(lev)):
            if len(line) < 2:
                continue
            g = LineString(line).intersection(bx)
            for part in (list(g.geoms) if isinstance(g, MultiLineString) else [g]):
                if part.geom_type == "LineString" and len(part.coords) >= 2 and part.length > 0.6:
                    s = part.simplify(simplify)
                    out.append({"v": round(float(lev), 1) if interval % 1 else int(lev),
                                "c": [[round(x, 1), round(y, 1)] for x, y in s.coords]})
    return out


def _wind(lon, lat, u, v, step):
    """شبكة رياح مُقلَّلة داخل الإطار: قيم بوحدة 0.5 م/ث (أعداد صحيحة)."""
    sx = max(1, int(round(step / abs(lon[1] - lon[0]))))
    i = np.where((lon >= WIDE[0]) & (lon <= WIDE[1]))[0][::sx]
    j = np.where((lat >= WIDE[2]) & (lat <= WIDE[3]))[0][::sx]
    uu, vv = u[np.ix_(j, i)], v[np.ix_(j, i)]
    q = lambda a: [int(round(x * 2)) for x in a.ravel()]
    return {"lon0": round(float(lon[i[0]]), 3), "lat0": round(float(lat[j[0]]), 3),
            "d": round(float(lon[i[1]] - lon[i[0]]), 3), "nx": len(i), "ny": len(j),
            "u": q(uu), "v": q(vv)}


def to_view(an, interval=4):
    ex, bx = an.extra, box(WIDE[0], WIDE[2], WIDE[1], WIDE[3])
    lon, lat = an.lon, an.lat

    def rows(df):
        out = []
        for _, r in df.iterrows():
            g = r.geometry.intersection(bx)
            for part in (list(g.geoms) if g.geom_type == "MultiLineString" else [g]):
                if part.geom_type == "LineString" and part.length > 1.0:
                    out.append({"type": r.feature,
                                "coords": [[round(x, 2), round(y, 2)] for x, y in part.coords]})
        return out

    layers = {}
    sfc = {"mslp": _lines(lon, lat, an.p, interval)}
    if "t2m" in ex:
        sfc["t2m"] = _lines(lon, lat, ex["t2m"], 4)
    if an.theta is not None:
        sfc["thw850"] = _lines(lon, lat, an.theta - 273.15, 2.0)
    if "u10" in ex:
        sfc["wind"] = _wind(lon, lat, ex["u10"], ex["v10"], 1.0)
    layers["sfc"] = sfc
    for L, zi, ti in ((850, 30, 5), (500, 60, 5), (300, 120, 5)):
        if L not in ex:
            continue
        d = ex[L]
        lay = {"z": _lines(lon, lat, d["z"], zi), "t": _lines(lon, lat, d["t"], ti),
               "wind": _wind(lon, lat, d["u"], d["v"], 2.0)}
        if L == 300:
            lay["jet"] = _lines(lon, lat, np.hypot(d["u"], d["v"]), 10, levels=[30, 40, 50, 60, 70, 80, 90],
                                sigma_deg=0.75)
        layers[str(L)] = lay
    return {
        "schema": "view_v1", "id": an.id, "model": an.model,
        "cycle": an.cycle.strftime("%Y-%m-%dT%H:00Z"), "fhr": an.fhr,
        "valid": an.valid.strftime("%Y-%m-%dT%H:00Z"), "extent": list(WIDE),
        "centers": [{"type": r.feature, "p": int(r.strength), "lon": round(r.geometry.x, 2),
                     "lat": round(r.geometry.y, 2)} for _, r in an.centers.iterrows()],
        "fronts": rows(an.fronts),
        "fronts_strict": rows(an.fronts_strict) if an.fronts_strict is not None else None,
        "troughs": rows(an.troughs), "surges": an.surges,
        "layers": layers,
    }

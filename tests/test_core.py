"""اختبارات أساسية: python -m pytest -q   أو   python tests/test_core.py"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import evaluate as ev                      # noqa: E402
import fronts_auto as fa                   # noqa: E402
import plot_me_fronts as pm                # noqa: E402


# ------------------------------------------------------------------ محلّل النشرة
def test_decode_coords_east_west_and_precision():
    assert pm.decode_coords("3500325E") == (32.5, 35.0)
    assert pm.decode_coords("4731193") == (-119.3, 47.3)            # صيغة WPC الأصلية (غرب)
    lon, lat = pm.decode_coords("351204512E")                       # 9 أرقام = مئات الدرجة
    assert abs(lon - 45.12) < 1e-9 and abs(lat - 35.12) < 1e-9


def test_bulletin_roundtrip(tmp_path):
    import pandas as pd
    from shapely.geometry import LineString, Point
    cen = pd.DataFrame([(None, "HIGH", 1030, Point(47.0, 19.25))],
                       columns=["valid", "feature", "strength", "geometry"])
    fr = pd.DataFrame([(None, "COLD", np.nan, LineString([(40.0, 40.0), (41.5, 38.25), (43.0, 36.5)]))],
                      columns=["valid", "feature", "strength", "geometry"])
    import datetime as dt
    p = tmp_path / "b.txt"
    fa.to_bulletin(cen, fr, dt.datetime(2026, 12, 15, 18), str(p))
    df = pm.parse_bulletin(str(p))
    assert set(df.feature) == {"HIGH", "COLD"}
    line = df[df.feature == "COLD"].geometry.iloc[0]
    assert np.allclose(list(line.coords), [(40.0, 40.0), (41.5, 38.25), (43.0, 36.5)])
    hi = df[df.feature == "HIGH"].iloc[0]
    assert hi.strength == 1030 and abs(hi.geometry.x - 47.0) < 1e-9


# ------------------------------------------------------------------ التقييم
def _front(t, pts):
    return {"type": t, "coords": pts}


def test_evaluate_perfect_and_shifted():
    ref = [_front("COLD", [[40, 20], [40, 40]])]
    s = ev.score(ref, ref, 250)
    assert ev.metrics(s["COLD"]) == (1.0, 1.0, 1.0)
    near = [_front("COLD", [[40, 21], [40, 41]])]                   # ~111 كم شمالاً
    pod, sr, csi = ev.metrics(ev.score(ref, near, 250)["ANY"])
    assert pod > 0.9 and sr > 0.9
    far = [_front("COLD", [[45, 20], [45, 40]])]                    # ~470 كم شرقاً
    pod, sr, csi = ev.metrics(ev.score(ref, far, 250)["ANY"])
    assert pod == 0.0 and sr == 0.0 and csi == 0.0


def test_evaluate_type_mismatch_and_no_front():
    ref = [_front("COLD", [[40, 20], [40, 40]])]
    pred = [_front("WARM", [[40, 20], [40, 40]])]
    s = ev.score(ref, pred, 250)
    assert ev.metrics(s["ANY"])[0] == 1.0                           # الموقع صحيح
    assert ev.metrics(s["COLD"])[0] == 0.0                          # النوع خطأ
    s = ev.score([], pred, 250)                                     # مرجع بلا جبهات
    assert ev.metrics(s["ANY"])[1] == 0.0                           # إنذار كاذب كامل


# ------------------------------------------------------------------ كشف الجبهات على مجال مثالي
def _ideal(u_fn):
    lon = np.arange(20, 70.01, 0.25)
    lat = np.arange(0, 55.01, 0.25)
    LL, LA = np.meshgrid(lon, lat)
    tau = 285.0 + 6.0 * np.tanh((LL - 45.0) / 1.2)                  # أدفأ شرقاً، تدرج ~5 K/°
    u = u_fn(LA)
    v = np.zeros_like(u)
    valid = np.ones_like(tau, dtype=bool)
    return fa.detect_from_fields(lon, lat, tau, tau.copy(), u, v, valid)


def test_ideal_cold_front_detected_and_oriented():
    df = _ideal(lambda la: np.full_like(la, 8.0))                   # ريح نحو الهواء الدافئ
    assert len(df) == 1 and df.feature.iloc[0] == "COLD"
    xs = np.array(df.geometry.iloc[0].coords)
    assert abs(xs[:, 0].mean() - 45.0) < 0.6                        # الموقع عند خط التدرج الأقصى
    assert xs[0, 1] > xs[-1, 1]            # الحركة شرقاً ⇒ الرمز يسار الاتجاه ⇒ الاتجاه من الشمال للجنوب


def test_ideal_warm_and_stationary():
    assert _ideal(lambda la: np.full_like(la, -8.0)).feature.tolist() == ["WARM"]
    assert _ideal(lambda la: np.zeros_like(la)).feature.tolist() == ["STNRY"]


def test_type_changes_along_the_line():
    df = _ideal(lambda la: np.where(la > 33.0, 8.0, -8.0))          # باردة شمالاً ودافئة جنوباً
    assert set(df.feature) == {"COLD", "WARM"}


if __name__ == "__main__":
    import tempfile
    import pathlib
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn(pathlib.Path(tempfile.mkdtemp())) if "tmp_path" in fn.__code__.co_varnames[:1] else fn()
            print("ok", name)


def test_ideal_trough_axis_and_surge():
    import numpy as np
    import regional as rg
    lon = np.arange(20, 70.01, 0.5); lat = np.arange(5, 50.01, 0.5)
    LL, LA = np.meshgrid(lon, lat)
    # وادٍ ضغطي ممتد شمالاً–جنوباً عند 40°E
    p = 1015 - 6 * np.exp(-((LL - 40) / 3.0) ** 2) + 0.0 * LA
    elev = np.zeros_like(p)
    tr = rg.detect_troughs(lon, lat, p, elev)
    assert len(tr) >= 1
    g = tr.geometry.iloc[0]
    xs = [c[0] for c in g.coords]
    assert abs(np.mean(xs) - 40) < 1.0 and g.length > 5
    u = np.full_like(p, 7.0); v = np.full_like(p, -7.0)     # رياح شمالية غربية 9.9 م/ث
    assert rg.detect_surges(lon, lat, u, v, speed=8.0)
    assert not rg.detect_surges(lon, lat, -u, v, speed=8.0)  # شمالية شرقية: ليست اندفاعاً


def test_consensus_two_models():
    import pandas as pd
    from shapely.geometry import LineString
    from consensus import consensus
    cols = ["valid", "feature", "strength", "geometry"]
    mk = lambda rows: pd.DataFrame([(None, t, None, LineString(c)) for t, c in rows], columns=cols)
    a = mk([("COLD", [(30, 35), (35, 38), (40, 40)]), ("WARM", [(50, 30), (55, 32)])])
    b = mk([("COLD", [(30, 35.5), (35, 38.4), (40, 40.3)]), ("COLD", [(60, 20), (65, 22)])])
    c = consensus(a, b, tol_km=100)
    assert len(c.agreed) == 1 and c.agreed.iloc[0].feature == "COLD"
    assert len(c.only_a) == 1 and len(c.only_b) == 1


def test_view_json_structure_and_clipping():
    import numpy as np
    import pandas as pd
    from shapely.geometry import LineString, Point
    import fronts_core as fc
    import viewdata as vd
    lon = np.arange(0, 100.01, 0.5); lat = np.arange(-5, 65.01, 0.5)
    LL, LA = np.meshgrid(lon, lat)
    p = 1015 + 8 * np.sin(np.deg2rad(LL * 3)) + 0 * LA
    cols = ["valid", "feature", "strength", "geometry"]
    fr = pd.DataFrame([(None, "COLD", None, LineString([(30, 40), (35, 45), (120, 50)]))], columns=cols)
    cen = pd.DataFrame([(None, "HIGH", 1030, Point(40, 40))], columns=cols)
    ex = {850: dict(z=1500 + 0 * p, t=5 + 0 * p, u=5 + 0 * p, v=0 * p),
          "u10": 3 + 0 * p, "v10": 0 * p, "t2m": 10 + 0 * p}
    import datetime as dt
    an = fc.Analysis("GFS", dt.datetime(2026, 1, 1), 0, dt.datetime(2026, 1, 1), lon, lat, p, cen, fr,
                     pd.DataFrame([], columns=cols), {}, extra=ex)
    v = vd.to_view(an)
    assert v["schema"] == "view_v1" and v["extent"] == list(fc.WIDE)
    xs = [c[0] for c in v["fronts"][0]["coords"]]
    assert max(xs) <= fc.WIDE[1] + 1e-6                      # الجبهة قُصَّت عند حدود الإطار
    assert v["layers"]["sfc"]["wind"]["nx"] > 10 and "850" in v["layers"] and "500" not in v["layers"]
    assert len(fc.to_case(an)["fronts"]) == 1                # حالة المراجعة تُقصّ عند إطار الشرق الأوسط

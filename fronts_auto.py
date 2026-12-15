"""كشف الجبهات آلياً من حقول GFS عند 850 هيكتوباسكال (طريقة معامل الجبهة الحراري TFP).

المنهج (Renard & Clarke 1965؛ Hewson 1998):
  1. τ = درجة حرارة الكرة الرطبة الكامنة θw عند المستوى (حرارة + رطوبة)، مصقولة قليلاً.
  2. G = |∇τ| قوة التدرج الحراري. الجبهة = خط أقصى تدرج:
        Ψ = ∇G · n̂ = 0   حيث n̂ = ∇τ/|∇τ| (يشير نحو الهواء الأدفأ)  وبشرط  ∂Ψ/∂n < 0
     (أي قمة التدرج وليس قاعه)، وبشرط G أكبر من عتبة (افتراضياً 2.5 كلفن/100كم) وتدرج θ الجاف ≥ 1.5 كلفن/100كم.
  3. النوع من الريح العمودية على الجبهة Vn = V·n̂ :
        Vn > +عتبة  → الريح تدفع الهواء البارد نحو الدافئ   → جبهة باردة (COLD)
        Vn < −عتبة  → الريح تدفع الهواء الدافئ نحو البارد   → جبهة دافئة (WARM)
        غير ذلك      → جبهة ثابتة (STNRY)
     يُقسَّم الخط الواحد إلى مقاطع بحسب النوع (كما في المنخفضات ذات الموجة).
  4. اتجاه رسم الخط يُضبط ليقع رمز الجبهة (مثلثات/أنصاف دوائر) في جهة حركتها.

حدود معروفة: لا تُكشف الجبهات المغلقة (OCFNT) ولا المحاور (TROF)؛ ما تحت ضغط سطحي منخفض
(مرتفعات) وما جنوب خط عرض دنيا (مدارية) يُستبعد؛ التمييز بين دافئة/ثابتة أضعف من الباردة.
"""
import contourpy
import metpy.calc as mpcalc
import numpy as np
import pandas as pd
from metpy.units import units
from scipy.ndimage import (binary_dilation, gaussian_filter, map_coordinates,
                           median_filter)
from shapely.geometry import LineString

KM_PER_DEG = 111.195


def theta_w(t_k, rh_pct, p_hpa):
    """درجة حرارة الكرة الرطبة الكامنة θw (كلفن): محافظة ولا تهيمن عليها الرطوبة كما θe."""
    td = mpcalc.dewpoint_from_relative_humidity(t_k * units.K,
                                                np.clip(rh_pct, 1, 100) * units.percent)
    p = np.full_like(t_k, p_hpa, dtype=float) * units.hPa
    return mpcalc.wet_bulb_potential_temperature(p, t_k * units.K, td).to("K").magnitude


def _grad(f, lat, lon):
    """التدرج (شرقاً، شمالاً) لكل كم."""
    gy = np.gradient(f, lat * KM_PER_DEG, axis=0)
    gx = np.gradient(f, lon, axis=1) / (KM_PER_DEG * np.cos(np.deg2rad(lat))[:, None])
    return gx, gy


def _nsmooth(f, valid, sigma):
    """صقل غاوسي مع تجاهل الخلايا غير الصالحة (تلافي تسرّب قيم تحت الأرض)."""
    num = gaussian_filter(np.where(valid, f, 0.0), sigma, mode="nearest")
    den = gaussian_filter(valid.astype(float), sigma, mode="nearest")
    out = num / np.maximum(den, 1e-6)
    return np.where(den > 0.2, out, np.nanmean(np.where(valid, f, np.nan)))


def _length_km(xy):
    lon, lat = xy[:, 0], xy[:, 1]
    dx = np.diff(lon) * np.cos(np.deg2rad((lat[1:] + lat[:-1]) / 2)) * KM_PER_DEG
    dy = np.diff(lat) * KM_PER_DEG
    return float(np.hypot(dx, dy).sum())


def _runs(code):
    out, s = [], 0
    for i in range(1, len(code) + 1):
        if i == len(code) or code[i] != code[s]:
            out.append([int(code[s]), s, i - 1])
            s = i
    return out


def detect_fronts(lon, lat, t850, rh850, u850, v850, sp_hpa, valid_time=None, level=850.0,
                  sigma_deg=0.75, gmin=2.5, gtheta_min=1.5, min_len_km=500.0, min_run_km=300.0,
                  vn_thresh=1.0, min_lat=18.0, extent=(20, 70, 8, 46),
                  terrain_margin_hpa=30.0, smooth_deg=0.5):
    """يعيد DataFrame بنفس أعمدة محلّل النشرات: valid, feature, strength, geometry."""
    lon = np.asarray(lon, float)
    lat = np.asarray(lat, float)
    step = float(abs(lon[1] - lon[0]))
    sig = sigma_deg / step

    # الصلاحية: فقط حيث المستوى فوق سطح الأرض بهامش (بعيداً عن الاستقراء تحت الأرض)
    valid = sp_hpa > (level + terrain_margin_hpa)
    bad = binary_dilation(~valid, iterations=max(1, int(1.0 / step)))
    ll_lon, ll_lat = np.meshgrid(lon, lat)
    box = ((ll_lon >= extent[0] - 1) & (ll_lon <= extent[1] + 1)
           & (ll_lat >= max(extent[2] - 1, min_lat)) & (ll_lat <= extent[3] + 1))

    tau = _nsmooth(theta_w(t850, rh850, level), valid, sig)
    # شرط حراري صريح: تباين θ الجاف (يستبعد خطوط الجفاف/الرطوبة بلا فرق حراري فعلي)
    theta = _nsmooth(t850 * (1000.0 / level) ** 0.2857, valid, sig)
    tgx, tgy = _grad(theta, lat, lon)
    u = _nsmooth(u850, valid, sig)
    v = _nsmooth(v850, valid, sig)

    gx, gy = _grad(tau, lat, lon)
    g = np.hypot(gx, gy)                             # كلفن/كم
    nx, ny = gx / np.maximum(g, 1e-9), gy / np.maximum(g, 1e-9)
    gs = gaussian_filter(g, sig / 2, mode="nearest")
    Gx, Gy = _grad(gs, lat, lon)
    psi = gaussian_filter(Gx * nx + Gy * ny, sig / 3, mode="nearest")
    px, py = _grad(psi, lat, lon)
    dpsi = px * nx + py * ny

    ok = ((g * 100.0 >= gmin) & (np.hypot(tgx, tgy) * 100.0 >= gtheta_min)
          & (dpsi < 0) & ~bad & box)
    gen = contourpy.contour_generator(lon, lat, np.ma.array(psi, mask=~ok))
    lines = gen.lines(0.0)

    def sample(field, xy):
        iy = (xy[:, 1] - lat[0]) / (lat[1] - lat[0])
        ix = (xy[:, 0] - lon[0]) / (lon[1] - lon[0])
        return map_coordinates(field, [iy, ix], order=1, mode="nearest")

    rows = []
    for xy in lines:
        xy = np.asarray(xy)
        if len(xy) < 8 or _length_km(xy) < min_len_km:
            continue
        # صقل متوسط متحرك لإزالة تعرج الشبكة (مع تثبيت الطرفين)
        w = max(3, int(smooth_deg / step * 1.0)) | 1
        if len(xy) > w:
            k = np.ones(w) / w
            pad = w // 2
            sm = np.column_stack([np.convolve(np.pad(xy[:, c], pad, mode="edge"), k, "valid")
                                  for c in (0, 1)])
            sm[0], sm[-1] = xy[0], xy[-1]
            xy = sm
        vn = sample(u, xy) * sample(nx, xy) + sample(v, xy) * sample(ny, xy)
        code = np.where(vn > vn_thresh, 1, np.where(vn < -vn_thresh, -1, 0))
        code = median_filter(code, size=max(5, int(3.0 / step) | 1), mode="nearest")
        runs = _runs(code)
        # دمج المقاطع القصيرة في المجاور الأطول
        changed = True
        while changed and len(runs) > 1:
            changed = False
            for k_, (c, s, e) in enumerate(runs):
                if _length_km(xy[s:e + 1]) < min_run_km:
                    nb = k_ - 1 if k_ > 0 else k_ + 1
                    if 0 < k_ < len(runs) - 1:
                        nb = k_ - 1 if (_length_km(xy[runs[k_ - 1][1]:runs[k_ - 1][2] + 1])
                                        >= _length_km(xy[runs[k_ + 1][1]:runs[k_ + 1][2] + 1])) else k_ + 1
                    code[s:e + 1] = runs[nb][0]
                    runs = _runs(code)
                    changed = True
                    break
        for c, s, e in runs:
            seg = xy[s:e + 1]
            if len(seg) < 4 or _length_km(seg) < min_run_km:
                continue
            nxm, nym = sample(nx, seg).mean(), sample(ny, seg).mean()
            if c != 0:
                mx, my = (nxm, nym) if c > 0 else (-nxm, -nym)   # اتجاه حركة الجبهة
                t = seg[-1] - seg[0]
                t = np.array([t[0] * np.cos(np.deg2rad(seg[:, 1].mean())), t[1]])
                left = np.array([-t[1], t[0]])                    # الرمز يقع يسار الاتجاه
                if left @ np.array([mx, my]) < 0:
                    seg = seg[::-1]
            geom = LineString(LineString(seg).simplify(step * 0.15).coords)
            rows.append((valid_time, {1: "COLD", -1: "WARM", 0: "STNRY"}[c], np.nan, geom))
    return pd.DataFrame(rows, columns=["valid", "feature", "strength", "geometry"])


def _tok(lon, lat):
    ew = "E" if lon >= 0 else "W"
    return f"{int(round(abs(lat) * 100)):04d}{int(round(abs(lon) * 100)):05d}{ew}"


def to_bulletin(centers, fronts, valid, path, note="AUTO-GENERATED FROM GFS (TFP, 850 HPA)"):
    """يكتب نشرة نصية قابلة للتعديل اليدوي ثم إعادة الرسم عبر --fronts."""
    lines = [note,
             "COORD = LAT(DD.DD)+LON(DDD.DD)+E/W ; 9 DIGITS = HUNDREDTHS OF A DEGREE",
             f"SURFACE PROG VALID {valid:%m%d%H}Z {valid:%Y}"]

    def wrap(head, toks, per=8):
        out = [head + " " + " ".join(toks[:per])]
        out += [" ".join(toks[i:i + per]) for i in range(per, len(toks), per)]
        return out

    for kind, key in (("HIGHS", "HIGH"), ("LOWS", "LOW")):
        sub = centers[centers.feature == key]
        if len(sub):
            toks = []
            for _, r in sub.iterrows():
                toks += [str(int(r.strength)), _tok(r.geometry.x, r.geometry.y)]
            lines += wrap(kind, toks)
    for _, r in fronts.iterrows():
        toks = [_tok(x, y) for x, y in r.geometry.coords]
        lines += wrap(r.feature, toks)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

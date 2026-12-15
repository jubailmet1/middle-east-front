"""ظواهر إقليمية (تجريبية): محاور الانخفاض الجوي (مثل منخفض البحر الأحمر) واندفاع الشمال.

المحاور: حروف انحناء الضغط (ridge detection)
    λ1 = أكبر قيمة ذاتية لمصفوفة هسّيان ضغط سطح البحر المصقول (هيكتوباسكال لكل (100 كم)²)،
    المحور = قمة λ1 على امتداد اتجاه الانحناء الأكبر (قمع غير الأعظم NMS) بشرط λ1 ≥ lam_min.
    تُستبعد المرتفعات (ضغط البحر المختزل غير موثوق) وتُتتبَّع المركّبات المتصلة الطويلة.
الاندفاع: مساحة رياح 10 م من القطاع 270°–360° وبسرعة ≥ speed (م/ث) فوق الخليج العربي وجواره.
لا تُكشف هنا جبهات الغبار ولا حدود نسيم البحر (لا تظهر بوضوح في GFS).
"""
import contourpy
import numpy as np
import pandas as pd
from scipy.ndimage import (binary_dilation, gaussian_filter, label, map_coordinates,
                           maximum_filter)
from shapely.geometry import LineString

KM = 111.195
EXTENT = (20, 70, 8, 46)
EMPTY = ["valid", "feature", "strength", "geometry"]
GULF_BOX = (44.0, 60.0, 22.0, 32.5)          # الخليج العربي وجواره للاندفاع الشمالي


def _grad(f, lat, lon):
    gy = np.gradient(f, lat * KM, axis=0)
    gx = np.gradient(f, lon, axis=1) / (KM * np.cos(np.deg2rad(lat))[:, None])
    return gx, gy


def detect_troughs(lon, lat, p, elev, valid_time=None, sigma_deg=1.0, lam_min=0.6,
                   min_len_km=600.0, max_elev=1500.0, extent=EXTENT, min_lat=8.0):
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    step = float(abs(lon[1] - lon[0]))
    ps = gaussian_filter(p, sigma_deg / step, mode="nearest")
    gx, gy = _grad(ps, lat, lon)
    pxx, pxy1 = _grad(gx, lat, lon)
    pxy2, pyy = _grad(gy, lat, lon)
    pxy = 0.5 * (pxy1 + pxy2)
    mean, diff = 0.5 * (pxx + pyy), 0.5 * (pxx - pyy)
    lam = mean + np.sqrt(diff ** 2 + pxy ** 2)
    L = lam * 1e4                                         # hPa/(100 km)^2
    th = 0.5 * np.arctan2(2 * pxy, pxx - pyy)             # اتجاه الانحناء الأكبر (شرق، شمال)
    ex, ey = np.cos(th), np.sin(th)

    jj, ii = np.indices(L.shape)
    cosphi = np.cos(np.deg2rad(lat))[:, None]
    d = 40.0                                              # كم
    dj = ey * d / KM / step
    di = ex * d / (KM * cosphi) / step
    Lp = map_coordinates(L, [jj + dj, ii + di], order=1, mode="nearest")
    Lm = map_coordinates(L, [jj - dj, ii - di], order=1, mode="nearest")
    LL, LA = np.meshgrid(lon, lat)
    box = ((LL >= extent[0] - 1) & (LL <= extent[1] + 1)
           & (LA >= max(extent[2] - 1, min_lat)) & (LA <= extent[3] + 1))
    high = maximum_filter(elev, size=int(1.0 / step) | 1) > max_elev
    mask = (L >= Lp) & (L >= Lm) & (L >= lam_min) & box & ~high

    lab, n = label(binary_dilation(mask, iterations=2), structure=np.ones((3, 3)))
    rows = []
    for k in range(1, n + 1):
        sel = mask & (lab == k)
        if sel.sum() < 8:
            continue
        y, x = LA[sel], LL[sel]
        xy = np.column_stack([x * KM * np.cos(np.deg2rad(y.mean())), y * KM])
        c = xy.mean(0)
        u, s, vt = np.linalg.svd(xy - c, full_matrices=False)
        t = (xy - c) @ vt[0]
        w = (xy - c) @ vt[1]
        length = t.max() - t.min()
        if length < min_len_km or (s[1] / max(s[0], 1e-9)) > 0.25:     # طويل ونحيف
            continue
        bins = np.arange(t.min(), t.max() + 25.0, 25.0)
        pts = []
        for b0, b1 in zip(bins[:-1], bins[1:]):
            m = (t >= b0) & (t < b1)
            if m.any():
                pts.append((x[m].mean(), y[m].mean()))
        if len(pts) < 4:
            continue
        g = LineString(pts).simplify(step * 0.3)
        rows.append((valid_time, "TROF", float(L[sel].mean()), g))
    return pd.DataFrame(rows, columns=EMPTY)


def detect_surges(lon, lat, u10, v10, speed=10.0, box=GULF_BOX, min_area_deg2=2.0):
    """مضلعات اندفاع الرياح الشمالية الغربية (م/ث) فوق الخليج: قائمة حلقات [[lon,lat],...]."""
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    spd = np.hypot(u10, v10)
    direction = (np.degrees(np.arctan2(-u10, -v10)) + 360.0) % 360.0   # الاتجاه الذي تهب منه الريح
    LL, LA = np.meshgrid(lon, lat)
    inbox = (LL >= box[0]) & (LL <= box[1]) & (LA >= box[2]) & (LA <= box[3])
    m = ((direction >= 270.0) & (direction <= 360.0) & (spd >= speed) & inbox).astype(float)
    m = gaussian_filter(m, 1.0)
    gen = contourpy.contour_generator(lon, lat, m)
    rings = []
    for line in gen.lines(0.5):
        line = np.asarray(line)
        if len(line) < 6:
            continue
        x, y = line[:, 0], line[:, 1]
        area = 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))
        if area >= min_area_deg2:
            rings.append([[round(float(a), 2), round(float(b), 2)] for a, b in line[::2]])
    return rings

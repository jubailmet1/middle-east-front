"""نواة المشروع بلا رسم: تحميل GFS، كشف المراكز والجبهات، تصدير حالة JSON.

تُستعمل من: plot_gfs_analysis.py (الرسم)، make_cases.py (حالات المراجعة)،
run_daily.py (التشغيل الآلي)، evaluate.py (التقييم).
"""
import dataclasses
import datetime as dt
import os
import sys
import urllib.error
import urllib.request

import contourpy
import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import gaussian_filter, maximum_filter, minimum_filter, uniform_filter
from shapely.geometry import LineString, MultiLineString, Point, box

import fronts_auto as fa
import regional as rg

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.environ.get("FRONTS_CACHE", os.path.join(HERE, "data"))
NOMADS = "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl"
BOX = dict(leftlon=0, rightlon=100, toplat=65, bottomlat=-5)  # منطقة التحليل الواسعة (أوروبا–أفريقيا–آسيا الوسطى)
EXTENT = (20, 70, 8, 46)                                      # إطار الشرق الأوسط (المراجعة والتقييم)
WIDE = (10, 80, 5, 60)                                        # إطار العارض الواسع
UPPER = (850, 500, 300)                                       # مستويات الطبقات العلوية
LEVELS = (1000, 975, 950, 925, 900, 850, 800, 750, 700, 650, 600)
EMPTY = ["valid", "feature", "strength", "geometry"]


# ----------------------------------------------------------------------------- تحميل
def latest_cycle(now=None):
    """أحدث دورة GFS يُفترض أنها نُشرت (تأخير ~4.5 ساعة)."""
    now = now or dt.datetime.now(dt.timezone.utc)
    t = now - dt.timedelta(hours=4, minutes=30)
    return t.replace(hour=t.hour // 6 * 6, minute=0, second=0, microsecond=0, tzinfo=None)


def grib_url(cycle, fhr, levels=LEVELS):
    d, h = cycle.strftime("%Y%m%d"), cycle.strftime("%H")
    q = ("dir=%%2Fgfs.%s%%2F%s%%2Fatmos&file=gfs.t%sz.pgrb2.0p25.f%03d" % (d, h, h, fhr)
         + "&var_PRMSL=on&var_HGT=on&var_PRES=on&var_TMP=on&var_RH=on&var_UGRD=on&var_VGRD=on"
         + "&lev_mean_sea_level=on&lev_surface=on&lev_10_m_above_ground=on&lev_2_m_above_ground=on" + "".join("&lev_%d_mb=on" % l for l in levels)
         + "&subregion=" + "".join("&%s=%s" % kv for kv in BOX.items()))
    return NOMADS + "?" + q


def fetch(cycle, fhr, levels=LEVELS):
    os.makedirs(CACHE, exist_ok=True)
    tag = "ml" if len(levels) > 4 else "p" + "-".join(str(l) for l in levels)
    path = os.path.join(CACHE, "gfs_%s_%s_f%03d.grib2" % (tag, cycle.strftime("%Y%m%d%H"), fhr))
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    req = urllib.request.Request(grib_url(cycle, fhr, levels),
                                 headers={"User-Agent": "middle-east-fronts"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    if data[:4] != b"GRIB":
        raise RuntimeError("الرد ليس ملف GRIB (غالباً الدورة غير جاهزة بعد)")
    with open(path, "wb") as f:
        f.write(data)
    return path


def get_field(cycle, fhr, levels=LEVELS, tries=4):
    """يحمّل الدورة المطلوبة، وإن لم تتوفر يرجع للأقدم (عند عدم تحديد الدورة يدوياً)."""
    last = None
    for k in range(tries):
        c = cycle - dt.timedelta(hours=6 * k)
        try:
            return c, fetch(c, fhr, levels)
        except (urllib.error.URLError, RuntimeError) as e:
            last = e
            print("تعذر تحميل دورة %s: %s" % (c.strftime("%Y-%m-%d %HZ"), e), file=sys.stderr)
    raise RuntimeError("فشل التحميل من NOMADS: %s" % last)


# ----------------------------------------------------------------------------- كشف
def find_centers(lon, lat, p, elev, min_prom=1.5, size_deg=10.0, edge=2.0,
                 max_elev=1000.0, margin=0.5, extent=None):
    """مراكز الضغط: قيم قصوى/دنيا محلية على حقل مصقول.

    شروط القبول: بروز عن متوسط المحيط (±5°) لا يقل عن min_prom هيكتوباسكال، وبعيد عن حدود
    البيانات (حيث تكون القيم القصوى زائفة)، وداخل إطار الخريطة، وفوق أرض ارتفاعها < max_elev م
    (ضغط سطح البحر المختزل فوق المرتفعات غير موثوق).
    """
    step = float(abs(lon[1] - lon[0]))
    ps = gaussian_filter(p, sigma=1.5 / step)
    n = int(size_deg / step) | 1
    local_mean = uniform_filter(ps, size=n, mode="nearest")
    high_ground = maximum_filter(elev, size=int(1.0 / step) | 1) > max_elev
    E = extent or WIDE
    ext = (E[0] + margin, E[1] - margin, E[2] + margin, E[3] - margin)
    inner = (lon.min() + edge, lon.max() - edge, lat.min() + edge, lat.max() - edge)
    rows = []
    for kind, flt, sign in (("HIGH", maximum_filter, 1), ("LOW", minimum_filter, -1)):
        mask = (ps == flt(ps, size=n, mode="nearest")) & (sign * (ps - local_mean) >= min_prom)
        for j, i in zip(*np.nonzero(mask)):
            x, y = float(lon[i]), float(lat[j])
            if (ext[0] <= x <= ext[1] and ext[2] <= y <= ext[3]
                    and inner[0] <= x <= inner[1] and inner[2] <= y <= inner[3]
                    and not high_ground[j, i]):
                rows.append((None, kind, round(float(ps[j, i])), Point(x, y)))
    return pd.DataFrame(rows, columns=EMPTY)


@dataclasses.dataclass
class Analysis:
    model: str
    cycle: dt.datetime
    fhr: int
    valid: dt.datetime
    lon: np.ndarray
    lat: np.ndarray
    p: np.ndarray                       # ضغط سطح البحر (hPa)
    centers: pd.DataFrame
    fronts: pd.DataFrame
    troughs: pd.DataFrame
    params: dict
    surges: list = dataclasses.field(default_factory=list)
    fronts_strict: object = None          # الجبهات بالعتبات المتحفظة (عند وضع المسودة)
    theta: object = None                 # θw عند مستوى الكشف (K) أو None
    extra: dict = dataclasses.field(default_factory=dict)   # حقول الطبقات للعارض الواسع
    note: str = ""

    @property
    def id(self):
        return "%s_%s_f%03d" % (self.model, self.cycle.strftime("%Y%m%d%H"), self.fhr)


def analyse(cycle=None, fhr=0, mode="isobaric", level=850, agl=800.0, detect=True,
            sigma_deg=0.75, gmin=2.5, gtheta_min=1.5, min_len_km=500.0, min_lat=18.0, regional=True):
    """تنزيل + كشف. cycle=None ⇒ أحدث دورة متاحة (مع الرجوع للأقدم عند الحاجة)."""
    levels = LEVELS if mode == "agl" else tuple(dict.fromkeys((level,) + UPPER))
    if cycle is None:
        cycle, path = get_field(latest_cycle(), fhr, levels)
    else:
        path = fetch(cycle, fhr, levels)

    def opn(lv, **extra_keys):
        return xr.open_dataset(path, engine="cfgrib", backend_kwargs={
            "indexpath": "", "filter_by_keys": {"typeOfLevel": lv, **extra_keys}})
    ds, dso, dsi = opn("meanSea"), opn("surface"), opn("isobaricInhPa")
    lon, lat = ds.longitude.values.astype(float), ds.latitude.values.astype(float)
    p = ds.prmsl.values / 100.0
    valid = pd.Timestamp(ds.valid_time.values).to_pydatetime()
    centers = find_centers(lon, lat, p, dso.orog.values, extent=WIDE)
    centers["valid"] = valid
    params = dict(mode=mode, level=level, agl=agl, sigma_deg=sigma_deg, gmin=gmin,
                  gtheta_min=gtheta_min, min_len_km=min_len_km, min_lat=min_lat)
    fronts = pd.DataFrame([], columns=EMPTY)
    if detect:
        kw = dict(valid_time=valid, sigma_deg=sigma_deg, gmin=gmin, gtheta_min=gtheta_min,
                  min_len_km=min_len_km, min_lat=min_lat)
        lv = np.atleast_1d(dsi.isobaricInhPa.values)
        if mode == "agl":
            fronts = fa.detect_fronts_agl(lon, lat, dsi.gh.values, dsi.t.values, dsi.r.values,
                                          dsi.u.values, dsi.v.values, lv, dso.orog.values,
                                          agl=agl, **kw)
        else:
            def lvl(x):                       # مستوى واحد قد يأتي 2D وليس 3D
                x = x.values
                return x if x.ndim == 2 else x[int(np.argmin(abs(lv - level)))]
            fronts = fa.detect_fronts(lon, lat, lvl(dsi.t), lvl(dsi.r), lvl(dsi.u), lvl(dsi.v),
                                      dso.sp.values / 100.0, level=float(level), **kw)
    theta = None
    try:                                   # حقل θw للعرض المرجعي في المحرر
        lv_ = np.atleast_1d(dsi.isobaricInhPa.values)
        k_ = int(np.argmin(abs(lv_ - level)))
        g = lambda x: (x.values if x.values.ndim == 2 else x.values[k_])
        theta = fa.theta_w(g(dsi.t), g(dsi.r), float(level))
    except Exception:
        theta = None
    extra = {}
    try:                                   # طبقات العارض الواسع (سطحية + 850/500/300)
        lv2 = np.atleast_1d(dsi.isobaricInhPa.values)
        for L in UPPER:
            k2 = int(np.argmin(abs(lv2 - L)))
            if abs(lv2[k2] - L) > 1 or dsi.t.values.ndim != 3:
                continue
            extra[L] = dict(z=dsi.gh.values[k2], t=dsi.t.values[k2] - 273.15,
                            u=dsi.u.values[k2], v=dsi.v.values[k2])
        try:
            d10 = opn("heightAboveGround", level=10)
            extra["u10"], extra["v10"] = d10.u10.values, d10.v10.values
            d2 = opn("heightAboveGround", level=2)
            extra["t2m"] = d2.t2m.values - 273.15
        except Exception:
            pass
    except Exception:
        extra = {}
    troughs, surges = pd.DataFrame([], columns=EMPTY), []
    if detect and regional:
        troughs = rg.detect_troughs(lon, lat, p, dso.orog.values, valid_time=valid, extent=WIDE)
        try:                                  # الرياح 10 م قد لا تكون في ملفات قديمة مخزّنة
            d10 = opn("heightAboveGround", level=10)
            surges = rg.detect_surges(lon, lat, d10.u10.values, d10.v10.values)
        except Exception:
            surges = []
    return Analysis("GFS", cycle, fhr, valid, lon, lat, p, centers, fronts, troughs, params,
                    surges=surges, theta=theta, extra=extra)


DRAFT = dict(gmin=1.8, gtheta_min=1.0, min_len_km=400.0)   # عتبات حساسة: مسودة للمراجعة البشرية


def analyse_draft(cycle=None, fhr=0, **kw):
    """مسودة للمحلل: كشف حساس (يلتقط أكثر ويُخطئ أكثر) + الجبهات المتحفظة محفوظة للمقارنة."""
    strict = analyse(cycle, fhr, regional=False, **kw)
    an = analyse(strict.cycle, fhr, **{**DRAFT, **kw})
    an.fronts_strict = strict.fronts
    an.params["preset"] = "draft"
    return an


# ----------------------------------------------------------------------------- تصدير JSON
def _r(arr, nd=2):
    return [[round(float(x), nd), round(float(y), nd)] for x, y in arr]


def isobar_lines(lon, lat, p, interval=4, sigma_deg=0.5, pad=2.0, simplify=0.03):
    step = float(abs(lon[1] - lon[0]))
    ps = gaussian_filter(p, sigma=sigma_deg / step)
    levels = np.arange(np.floor(ps.min() / interval) * interval, ps.max() + interval, interval)
    gen = contourpy.contour_generator(lon, lat, ps)
    bx = box(EXTENT[0] - pad, EXTENT[2] - pad, EXTENT[1] + pad, EXTENT[3] + pad)
    out = []
    for lev in levels:
        for line in gen.lines(float(lev)):
            if len(line) < 2:
                continue
            g = LineString(line).intersection(bx)
            parts = list(g.geoms) if isinstance(g, MultiLineString) else [g]
            for part in parts:
                if part.geom_type == "LineString" and len(part.coords) >= 2:
                    s = part.simplify(simplify)
                    out.append({"p": int(lev), "c": _r(s.coords)})
    return out


def theta_lines(lon, lat, th, interval=2.0, sigma_deg=0.5, pad=2.0, simplify=0.05):
    """خطوط θw (°م) كل interval درجة، مصقولة، لتُعرض مرجعاً حرارياً في المحرر."""
    step = float(abs(lon[1] - lon[0]))
    t = gaussian_filter(th - 273.15, sigma=sigma_deg / step)
    gen = contourpy.contour_generator(lon, lat, t)
    bx = box(EXTENT[0] - pad, EXTENT[2] - pad, EXTENT[1] + pad, EXTENT[3] + pad)
    out = []
    for lev in np.arange(np.floor(t.min() / interval) * interval, t.max() + interval, interval):
        for line in gen.lines(float(lev)):
            if len(line) < 2:
                continue
            g = LineString(line).intersection(bx)
            for part in (list(g.geoms) if isinstance(g, MultiLineString) else [g]):
                if part.geom_type == "LineString" and len(part.coords) >= 2:
                    out.append({"v": int(lev), "c": _r(part.simplify(simplify).coords)})
    return out


def to_case(an, interval=4):
    """حالة JSON للمراجعة والتقييم والأرشفة (مخطط case_v1)."""
    bx = box(*(EXTENT[0], EXTENT[2], EXTENT[1], EXTENT[3]))

    def front_rows(df):
        rows = []
        for _, r in df.iterrows():
            g = r.geometry.intersection(bx)             # المراجعة والتقييم داخل إطار الشرق الأوسط فقط
            for part in (list(g.geoms) if g.geom_type == "MultiLineString" else [g]):
                if part.geom_type == "LineString" and part.length > 1.5:
                    rows.append({"type": r.feature, "coords": _r(part.coords)})
        return rows
    return {
        "schema": "case_v1",
        "id": an.id, "model": an.model,
        "cycle": an.cycle.strftime("%Y-%m-%dT%H:00Z"), "fhr": an.fhr,
        "valid": an.valid.strftime("%Y-%m-%dT%H:00Z"),
        "extent": list(EXTENT),
        "params": an.params,
        "centers": [{"type": r.feature, "p": int(r.strength), "lon": round(r.geometry.x, 2),
                     "lat": round(r.geometry.y, 2)} for _, r in an.centers.iterrows()
                    if EXTENT[0] <= r.geometry.x <= EXTENT[1] and EXTENT[2] <= r.geometry.y <= EXTENT[3]],
        "fronts": front_rows(an.fronts),
        "fronts_strict": front_rows(an.fronts_strict) if an.fronts_strict is not None else None,
        "troughs": front_rows(an.troughs),
        "surges": an.surges,
        "isobars": isobar_lines(an.lon, an.lat, an.p, interval),
        "theta": theta_lines(an.lon, an.lat, an.theta) if an.theta is not None else [],
        "theta_level": an.params.get("level"),
    }

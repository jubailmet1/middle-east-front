#!/usr/bin/env python3
"""خريطة ضغط سطح البحر الحقيقية من GFS للشرق الأوسط، مع مراكز المرتفعات والمنخفضات،
ويمكن وضع جبهات مرسومة يدوياً فوقها (ملف نشرة بصيغة plot_me_fronts.py).

المصدر: NOAA/NCEP GFS 0.25° عبر خادم NOMADS (grib filter: متغير PRMSL ومنطقة فقط ~90KB).

أمثلة:
    python plot_gfs_analysis.py                          # أحدث دورة متاحة، التحليل f000
    python plot_gfs_analysis.py --fhr 24                 # توقع +24 ساعة
    python plot_gfs_analysis.py --cycle 2026121506       # دورة محددة (YYYYMMDDHH)
    python plot_gfs_analysis.py --fronts my_fronts.txt   # جبهاتك اليدوية فوق الضغط الحقيقي

ملاحظة: الجبهات لا تُستخرج آلياً من GFS هنا؛ المحلل يرسمها بنفسه، والضغط والمراكز حقيقية.
ضغط سطح البحر المختزل فوق المرتفعات (إيران، الأناضول، الحبشة) قد يعطي مراكز زائفة صغيرة.
"""
import argparse
import datetime as dt
import os
import sys
import urllib.error
import urllib.request

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import gaussian_filter, maximum_filter, minimum_filter, uniform_filter
from shapely.geometry import Point

import fronts_auto as fa
import plot_me_fronts as pm

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "data")
NOMADS = "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl"
BOX = dict(leftlon=5, rightlon=85, toplat=55, bottomlat=-5)  # أوسع من إطار الخريطة لكشف المراكز عند الأطراف


def latest_cycle(now=None):
    """أحدث دورة GFS يُفترض أنها نُشرت (تأخير ~4.5 ساعة)."""
    now = now or dt.datetime.now(dt.timezone.utc)
    t = now - dt.timedelta(hours=4, minutes=30)
    return t.replace(hour=t.hour // 6 * 6, minute=0, second=0, microsecond=0, tzinfo=None)


LEVELS = (1000, 975, 950, 925, 900, 850, 800, 750, 700, 650, 600)


def grib_url(cycle, fhr, levels=LEVELS):
    d, h = cycle.strftime("%Y%m%d"), cycle.strftime("%H")
    q = (f"dir=%2Fgfs.{d}%2F{h}%2Fatmos&file=gfs.t{h}z.pgrb2.0p25.f{fhr:03d}"
         "&var_PRMSL=on&var_HGT=on&var_PRES=on&var_TMP=on&var_RH=on&var_UGRD=on&var_VGRD=on"
         "&lev_mean_sea_level=on&lev_surface=on" + "".join(f"&lev_{l}_mb=on" for l in levels)
         + "&subregion="
         + "".join(f"&{k}={v}" for k, v in BOX.items()))
    return f"{NOMADS}?{q}"


def fetch(cycle, fhr, levels=LEVELS):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"gfs_{"ml" if len(levels) > 1 else f"p{levels[0]}"}_{cycle:%Y%m%d%H}_f{fhr:03d}.grib2")
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    req = urllib.request.Request(grib_url(cycle, fhr, levels), headers={"User-Agent": "middle-east-fronts"})
    with urllib.request.urlopen(req, timeout=90) as r:
        data = r.read()
    if data[:4] != b"GRIB":
        raise RuntimeError("الرد ليس ملف GRIB (غالباً الدورة غير جاهزة بعد)")
    with open(path, "wb") as f:
        f.write(data)
    return path


def get_field(cycle, fhr, levels=LEVELS, tries=4):
    """يحمّل الدورة المطلوبة، وإن لم تتوفر يرجع للدورات الأقدم (إذا لم تُحدَّد الدورة يدوياً)."""
    last = None
    for k in range(tries):
        c = cycle - dt.timedelta(hours=6 * k)
        try:
            return c, fetch(c, fhr, levels)
        except (urllib.error.URLError, RuntimeError) as e:
            last = e
            print(f"تعذر تحميل دورة {c:%Y-%m-%d %HZ}: {e}", file=sys.stderr)
    sys.exit(f"فشل التحميل من NOMADS: {last}")


def find_centers(lon, lat, p, elev, min_prom=1.5, size_deg=10.0, edge=2.0,
                 max_elev=1000.0, margin=0.5):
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
    ext = (20 + margin, 70 - margin, 8 + margin, 46 - margin)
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
    return pd.DataFrame(rows, columns=["valid", "feature", "strength", "geometry"])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cycle", help="YYYYMMDDHH (UTC)؛ الافتراضي أحدث دورة")
    ap.add_argument("--fhr", type=int, default=0, help="ساعة التوقع (0 = تحليل)")
    ap.add_argument("--fronts", help="ملف نشرة جبهات يدوية بدل الكشف الآلي (الجبهات والمحاور فقط)")
    ap.add_argument("--no-fronts", action="store_true", help="بدون جبهات")
    ap.add_argument("--save-bulletin", help="يحفظ المراكز والجبهات في نشرة نصية قابلة للتعديل")
    ap.add_argument("--mode", choices=("agl", "isobaric"), default="isobaric",
                    help="isobaric: مستوى ضغطي ثابت (افتراضي، محافظ) | agl: ارتفاع ثابت فوق الأرض (تجريبي، يغطي الهضاب)")
    ap.add_argument("--agl", type=float, default=800.0, help="الارتفاع فوق الأرض (م) في الوضع agl")
    ap.add_argument("--level", type=int, default=850, choices=LEVELS,
                    help="مستوى الضغط (hPa) في الوضع isobaric")
    ap.add_argument("--gmin", type=float, default=2.5, help="عتبة تدرج θw (كلفن/100كم)")
    ap.add_argument("--gtheta", type=float, default=1.5, help="عتبة تدرج θ الجاف (كلفن/100كم)")
    ap.add_argument("--min-lat", type=float, default=18.0, help="أدنى خط عرض لكشف الجبهات")
    ap.add_argument("--sigma", type=float, default=0.75, help="صقل الحقول (درجات)")
    ap.add_argument("--min-len", type=float, default=500.0, help="أقل طول للجبهة (كم)")
    ap.add_argument("--interval", type=int, default=4, help="فاصل الضغط المتساوي (hPa)")
    ap.add_argument("-o", "--out", default=os.path.join(HERE, "gfs_middle_east.png"))
    ap.add_argument("--dpi", type=int, default=160)
    a = ap.parse_args()

    levels = LEVELS if a.mode == "agl" else (a.level,)
    if a.cycle:
        cycle = dt.datetime.strptime(a.cycle, "%Y%m%d%H")
        path, cyc = fetch(cycle, a.fhr, levels), cycle
    else:
        cyc, path = get_field(latest_cycle(), a.fhr, levels)

    def opn(level):
        return xr.open_dataset(path, engine="cfgrib", backend_kwargs={
            "indexpath": "", "filter_by_keys": {"typeOfLevel": level}})
    ds, dso, dsi = opn("meanSea"), opn("surface"), opn("isobaricInhPa")
    lon, lat = ds.longitude.values, ds.latitude.values
    p = ds.prmsl.values / 100.0                      # Pa -> hPa
    elev = dso.orog.values                           # م
    valid = pd.Timestamp(ds.valid_time.values).to_pydatetime()
    centers = find_centers(lon, lat, p, elev)
    centers["valid"] = valid

    if a.no_fronts:
        fronts = centers.iloc[0:0]
    elif a.fronts:
        fr = pm.parse_bulletin(a.fronts)
        fronts = fr[fr.feature.isin(pm.FRONTS)]
    else:
        kw = dict(valid_time=valid, sigma_deg=a.sigma, gmin=a.gmin, gtheta_min=a.gtheta,
                  min_len_km=a.min_len, min_lat=a.min_lat)
        lv = dsi.isobaricInhPa.values
        if a.mode == "agl":
            fronts = fa.detect_fronts_agl(lon, lat, dsi.gh.values, dsi.t.values, dsi.r.values,
                                          dsi.u.values, dsi.v.values, lv, dso.orog.values,
                                          agl=a.agl, **kw)
        else:
            def lvl(x):                     # مستوى واحد قد يأتي 2D وليس 3D
                x = x.values
                return x if x.ndim == 2 else x[int(np.argmin(abs(lv - a.level)))]
            fronts = fa.detect_fronts(lon, lat, lvl(dsi.t), lvl(dsi.r), lvl(dsi.u), lvl(dsi.v),
                                      dso.sp.values / 100.0,
                                      level=float(a.level), **kw)
    if a.save_bulletin:
        fa.to_bulletin(centers, fronts, valid, a.save_bulletin,
                       note="MANUAL FRONTS" if a.fronts else "AUTO-GENERATED FROM GFS (TFP)")

    countries, res = pm.load_countries()
    proj = ccrs.LambertConformal(central_longitude=45, central_latitude=27,
                                 standard_parallels=(20, 38))
    fig = plt.figure(figsize=(11, 8.6), dpi=a.dpi)
    ax = fig.add_axes([0.05, 0.10, 0.90, 0.78], projection=proj)
    pm.make_base_map(ax, countries)

    # خطوط الضغط المتساوي
    ps = gaussian_filter(p, sigma=1.0 / abs(lon[1] - lon[0]) * 0.5)
    levels = np.arange(np.floor(ps.min() / a.interval) * a.interval,
                       ps.max() + a.interval, a.interval)
    cs = ax.contour(lon, lat, ps, levels=levels, transform=pm.PC, colors="#4b5563",
                    linewidths=np.where(levels % 20 == 0, 1.2, 0.6).tolist(), zorder=3)
    ax.clabel(cs, levels=list(levels), fmt="%d", fontsize=8, inline=True)

    pm.plot_features(ax, centers)
    pm.plot_features(ax, fronts, do_smooth=bool(a.fronts))   # الآلية مصقولة مسبقاً
    keys = [k for k in ("COLD", "WARM", "OCFNT", "STNRY", "TROF") if (fronts.feature == k).any()]
    pm.draw_legend(fig, keys)

    fig.text(0.5, 0.945, pm.ar("ضغط سطح البحر والمرتفعات والمنخفضات – الشرق الأوسط"),
             ha="center", fontsize=18, fontweight="bold")
    note = ("manual fronts" if a.fronts else "no fronts" if a.no_fronts
            else f"auto fronts (TFP, {a.agl:.0f} m AGL)" if a.mode == "agl"
            else f"auto fronts (TFP, {a.level} hPa)")
    fig.text(0.5, 0.905,
             f"GFS 0.25°  |  cycle {cyc:%Y-%m-%d %H}Z +{a.fhr:03d}h  |  "
             f"valid {valid:%Y-%m-%d %H}:00 UTC  |  {note}",
             ha="center", fontsize=10.5, color="#4b5563")
    fig.text(0.05, 0.035,
             f"Data: NOAA/NCEP GFS via NOMADS · isobars every {a.interval} hPa · "
             f"MetPy · Cartopy · Natural Earth {res}", fontsize=8, color="#6b7280")
    fig.savefig(a.out, dpi=a.dpi, facecolor="white")
    print(f"saved {a.out} | cycle {cyc:%Y-%m-%d %HZ} f{a.fhr:03d} | "
          f"highs={int((centers.feature == 'HIGH').sum())} lows={int((centers.feature == 'LOW').sum())} "
          f"fronts={fronts.feature.value_counts().to_dict()}")


if __name__ == "__main__":
    main()

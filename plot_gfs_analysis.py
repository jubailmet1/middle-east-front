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
import os

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

import fronts_auto as fa
import fronts_core as fc
import plot_me_fronts as pm

HERE = os.path.dirname(os.path.abspath(__file__))


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cycle", help="YYYYMMDDHH (UTC)؛ الافتراضي أحدث دورة")
    ap.add_argument("--fhr", type=int, default=0, help="ساعة التوقع (0 = تحليل)")
    ap.add_argument("--fronts", help="ملف نشرة جبهات يدوية بدل الكشف الآلي (الجبهات والمحاور فقط)")
    ap.add_argument("--no-fronts", action="store_true", help="بدون جبهات")
    ap.add_argument("--save-bulletin", help="يحفظ المراكز والجبهات في نشرة نصية قابلة للتعديل")
    ap.add_argument("--mode", choices=("agl", "isobaric"), default="isobaric",
                    help="isobaric: مستوى ضغطي ثابت (افتراضي، محافظ) | agl: ارتفاع ثابت فوق الأرض (تجريبي)")
    ap.add_argument("--agl", type=float, default=800.0, help="الارتفاع فوق الأرض (م) في الوضع agl")
    ap.add_argument("--level", type=int, default=850, choices=fc.LEVELS,
                    help="مستوى الضغط (hPa) في الوضع isobaric")
    ap.add_argument("--gmin", type=float, default=2.5, help="عتبة تدرج θw (كلفن/100كم)")
    ap.add_argument("--gtheta", type=float, default=1.5, help="عتبة تدرج θ الجاف (كلفن/100كم)")
    ap.add_argument("--min-lat", type=float, default=18.0, help="أدنى خط عرض لكشف الجبهات")
    ap.add_argument("--sigma", type=float, default=0.75, help="صقل الحقول (درجات)")
    ap.add_argument("--min-len", type=float, default=500.0, help="أقل طول للجبهة (كم)")
    ap.add_argument("--interval", type=int, default=4, help="فاصل الضغط المتساوي (hPa)")
    ap.add_argument("-o", "--out", default=os.path.join(HERE, "gfs_middle_east.png"))
    ap.add_argument("--dpi", type=int, default=160)
    return ap


def render(an, fronts, out, mode_note, interval=4, dpi=160, countries=None, res="",
           troughs=None):
    """يرسم تحليلاً (Analysis) مع الجبهات المعطاة إلى ملف PNG."""
    if countries is None:
        countries, res = pm.load_countries()
    proj = ccrs.LambertConformal(central_longitude=45, central_latitude=27,
                                 standard_parallels=(20, 38))
    fig = plt.figure(figsize=(11, 8.6), dpi=dpi)
    ax = fig.add_axes([0.05, 0.10, 0.90, 0.78], projection=proj)
    pm.make_base_map(ax, countries)

    lon, lat, p = an.lon, an.lat, an.p
    ps = gaussian_filter(p, sigma=1.0 / abs(lon[1] - lon[0]) * 0.5)
    levels = np.arange(np.floor(ps.min() / interval) * interval, ps.max() + interval, interval)
    cs = ax.contour(lon, lat, ps, levels=levels, transform=pm.PC, colors="#4b5563",
                    linewidths=np.where(levels % 20 == 0, 1.2, 0.6).tolist(), zorder=3)
    ax.clabel(cs, levels=list(levels), fmt="%d", fontsize=8, inline=True)

    pm.plot_features(ax, an.centers)
    manual = mode_note.startswith("manual")
    pm.plot_features(ax, fronts, do_smooth=manual)            # الآلية مصقولة مسبقاً
    tr = an.troughs if troughs is None else troughs
    if len(tr):
        pm.plot_features(ax, tr, do_smooth=True)
    for ring in getattr(an, "surges", []):
        xy = np.array(ring)
        ax.fill(xy[:, 0], xy[:, 1], transform=pm.PC, color="#2a9d8f", alpha=0.28,
                zorder=4, lw=0)
        ax.plot(xy[:, 0], xy[:, 1], transform=pm.PC, color="#2a9d8f", lw=1.2, zorder=4)
    allf = pd.concat([fronts, tr]) if len(tr) else fronts
    keys = [k for k in ("COLD", "WARM", "OCFNT", "STNRY", "TROF") if (allf.feature == k).any()]
    pm.draw_legend(fig, keys)

    fig.text(0.5, 0.945, pm.ar("ضغط سطح البحر والمرتفعات والمنخفضات – الشرق الأوسط"),
             ha="center", fontsize=18, fontweight="bold")
    fig.text(0.5, 0.905,
             "%s 0.25°  |  cycle %s Z +%03dh  |  valid %s:00 UTC  |  %s" % (
                 an.model, an.cycle.strftime("%Y-%m-%d %H"), an.fhr,
                 an.valid.strftime("%Y-%m-%d %H"), mode_note),
             ha="center", fontsize=10.5, color="#4b5563")
    fig.text(0.05, 0.035,
             "Data: NOAA/NCEP GFS via NOMADS · isobars: GFS mean sea level pressure (PRMSL), every %d hPa, bold every 20 · MetPy · Cartopy · "
             "Natural Earth %s · EXPERIMENTAL" % (interval, res), fontsize=8, color="#6b7280")
    fig.savefig(out, dpi=dpi, facecolor="white")
    plt.close(fig)


def main():
    a = build_parser().parse_args()
    cycle = pd.to_datetime(a.cycle, format="%Y%m%d%H").to_pydatetime() if a.cycle else None
    an = fc.analyse(cycle, a.fhr, mode=a.mode, level=a.level, agl=a.agl,
                    detect=not (a.no_fronts or a.fronts), sigma_deg=a.sigma, gmin=a.gmin,
                    gtheta_min=a.gtheta, min_len_km=a.min_len, min_lat=a.min_lat)
    if a.no_fronts:
        fronts, note = an.fronts, "no fronts"
    elif a.fronts:
        fr = pm.parse_bulletin(a.fronts)
        fronts, note = fr[fr.feature.isin(pm.FRONTS)], "manual fronts"
    else:
        fronts = an.fronts
        note = ("auto fronts (TFP, %.0f m AGL)" % a.agl if a.mode == "agl"
                else "auto fronts (TFP, %d hPa)" % a.level)
    if a.save_bulletin:
        fa.to_bulletin(an.centers, fronts, an.valid, a.save_bulletin,
                       note="MANUAL FRONTS" if a.fronts else "AUTO-GENERATED FROM GFS (TFP)")
    render(an, fronts, a.out, note, a.interval, a.dpi)
    print("saved %s | cycle %s f%03d | highs=%d lows=%d fronts=%s" % (
        a.out, an.cycle.strftime("%Y-%m-%d %HZ"), an.fhr,
        int((an.centers.feature == "HIGH").sum()), int((an.centers.feature == "LOW").sum()),
        fronts.feature.value_counts().to_dict()))


if __name__ == "__main__":
    main()

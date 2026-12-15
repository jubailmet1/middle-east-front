#!/usr/bin/env python3
"""رسم الجبهات السطحية للشرق الأوسط بالرموز التقليدية (MetPy + Cartopy).

الفكرة مأخوذة من مثال MetPy "Plotting Surface Analysis" الذي يفك نشرات WPC النصية.
محلّل MetPy الأصلي يفترض خطوط طول غربية فقط (أمريكا الشمالية)، لذلك هنا محلّل
مكافئ يقبل اللاحقة E/W بعد كل إحداثية، بنفس بنية النشرة:

    SURFACE PROG VALID 121518Z 2026       (شهر يوم ساعة)
    HIGHS 1036 4350620E ...               (الضغط ثم المواقع)
    COLD  3500320E 3300295E ...           (نقاط الجبهة)
    الإحداثية = عرض (DD.D) + طول (DDD.D) + E/W   مثال 3500325E = 35.0N 32.5E

الاستخدام:
    python plot_me_fronts.py [bulletin.txt] [-o out.png]
"""
import argparse
import os
import re
import string
from datetime import datetime, timezone

import cartopy.crs as ccrs
import matplotlib
import numpy as np
import pandas as pd
from scipy.interpolate import splev, splprep
from shapely.geometry import LineString, Point

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from metpy.plots import (ColdFront, OccludedFront, StationaryFront,  # noqa: E402
                         WarmFront)

HERE = os.path.dirname(os.path.abspath(__file__))
PC = ccrs.PlateCarree()
FONT = "DejaVu Sans"  # يدعم الحروف العربية؛ يمكن استبداله بـ Noto Naskh Arabic
plt.rcParams["font.family"] = FONT


def ar(text):
    """matplotlib >= 3.10 يشكّل العربية ويعالج اتجاهها بنفسه (raqm)؛ لذا يُمرَّر النص كما هو.
    مع نسخ أقدم ثبّت arabic-reshaper وpython-bidi وأعِد: get_display(reshape(text))."""
    return text


# --------------------------------------------------------------------------- #
# المحلّل: نفس منطق parse_wpc_surface_bulletin لكن يدعم الطول الشرقي
# --------------------------------------------------------------------------- #
def decode_coords(token):
    hemi = token[-1].upper()
    digits = token[:-1] if hemi in "EW" else token
    if hemi not in "EW":
        hemi = "W"  # الافتراضي في نشرات WPC
    split = {7: 3, 9: 4}.get(len(digits), len(digits) // 2)   # 9 أرقام = مئات الدرجة
    # الفاصلة العشرية بعد رقمين للعرض وثلاثة للطول (7 أرقام = أعشار، 9 أرقام = مئات الدرجة)
    lat = float(digits[:split][:2] + "." + digits[:split][2:])
    lon = float(digits[split:][:3] + "." + digits[split:][3:])
    return (lon if hemi == "E" else -lon), lat


FRONTS = {"WARM", "COLD", "STNRY", "OCFNT", "TROF"}


def parse_bulletin(path):
    rows, valid, year = [], None, datetime.now(timezone.utc).year
    with open(path, encoding="utf-8") as f:
        text = f.read()
    # الأسطر التي تبدأ برقم تكمل السطر السابق (كما في نشرات WPC)
    lines = []
    for line in text.splitlines():
        if not line.strip():
            continue
        if lines and line[0].isdigit():
            lines[-1] += " " + line
        else:
            lines.append(line)
    for line in lines:
        parts = line.split()
        if "VALID" in parts:
            i = parts.index("VALID")
            dt = parts[i + 1]
            if len(parts) > i + 2 and re.fullmatch(r"\d{4}", parts[-1]):
                year = int(parts[-1])
            valid = datetime(year, int(dt[:2]), int(dt[2:4]), int(dt[4:6]))
            continue
        feat, info = parts[0], parts[1:]
        if feat in ("HIGHS", "LOWS"):
            strength = np.nan
            for item in info:
                if len(item) <= 4 and item[0] in "891":
                    strength = int(item)
                else:
                    rows.append((valid, feat.rstrip("S"), strength,
                                 Point(decode_coords(item))))
        elif feat in FRONTS:
            strength = np.nan
            if info and info[0][0] in string.ascii_letters:
                strength, info = info[0], info[1:]
            pts = [decode_coords(p) for p in info]
            rows.append((valid, feat, strength, LineString(pts)))
    return pd.DataFrame(rows, columns=["valid", "feature", "strength", "geometry"])


# --------------------------------------------------------------------------- #
# الخريطة الأساسية
# --------------------------------------------------------------------------- #
def load_countries():
    """بيانات الدول: Natural Earth 50m عبر Cartopy إن توفر الإنترنت، وإلا الملف المرفق."""
    import cartopy.io.shapereader as shpreader
    from shapely.geometry import shape
    try:
        shp = shpreader.natural_earth("50m", "cultural", "admin_0_countries")
        return list(shpreader.Reader(shp).geometries()), "50m"
    except Exception:
        import shapefile
        r = shapefile.Reader(os.path.join(HERE, "medata", "naturalearth_lowres.shp"))
        return [shape(s.__geo_interface__) for s in r.shapes()], "110m"


SEAS = [  # (نص, طول, عرض)
    ("البحر المتوسط", 27.0, 34.2), ("البحر الأحمر", 38.2, 20.0),
    ("الخليج العربي", 51.9, 27.4), ("بحر العرب", 57.5, 13.2),
    ("بحر قزوين", 51.0, 41.5), ("البحر الأسود", 34.5, 43.0),
]
COUNTRIES = [
    ("مصر", 29.8, 26.5), ("ليبيا", 22.8, 23.0), ("السودان", 29.0, 15.5),
    ("السعودية", 41.0, 27.6), ("اليمن", 47.0, 15.8), ("عُمان", 56.5, 20.5),
    ("العراق", 43.7, 33.2), ("سوريا", 38.5, 35.0), ("تركيا", 34.5, 39.0),
    ("إيران", 54.0, 32.5), ("أفغانستان", 66.0, 34.0), ("باكستان", 68.5, 28.5),
    ("تركمانستان", 59.5, 39.5), ("إريتريا", 38.5, 15.5),
]


def make_base_map(ax, countries):
    ax.set_extent([20, 70, 8, 46], crs=PC)
    ax.set_facecolor("#cfe3f1")                       # البحر
    ax.add_geometries(countries, PC, facecolor="#f3ecdc",
                      edgecolor="#8a8f98", linewidth=0.6, zorder=1)
    gl = ax.gridlines(crs=PC, draw_labels=True, linewidth=0.4, color="#7d8794",
                      alpha=0.45, linestyle=":",
                      xlocs=range(20, 71, 10), ylocs=range(10, 46, 5))
    gl.top_labels = gl.right_labels = False
    gl.x_inline = gl.y_inline = False
    gl.rotate_labels = False
    gl.xlabel_style = gl.ylabel_style = {"size": 9, "color": "#4b5563"}
    for t, lon, lat in SEAS:
        ax.text(lon, lat, ar(t), transform=PC, fontsize=10,
                color="#3b6e96", ha="center", va="center", zorder=2)
    for t, lon, lat in COUNTRIES:
        ax.text(lon, lat, ar(t), transform=PC, fontsize=10, color="#9aa0a8",
                ha="center", va="center", zorder=2)


# --------------------------------------------------------------------------- #
# رسم المعالم
# --------------------------------------------------------------------------- #
def smooth(xs, ys, n=250):
    """تنعيم الخط بمنحنى spline حتى تبدو الجبهة منحنية لا مضلعة."""
    if len(xs) < 3:
        return np.array(xs), np.array(ys)
    k = min(3, len(xs) - 1)
    tck, _ = splprep([xs, ys], k=k, s=0)
    x, y = splev(np.linspace(0, 1, n), tck)
    return np.asarray(x), np.asarray(y)


def front_styles(size=6, spacing=1.0):
    return {
        "COLD":  dict(color="#1f4fd8", lw=2.2,
                      path_effects=[ColdFront(size=size, spacing=spacing)]),
        "WARM":  dict(color="#d62728", lw=2.2,
                      path_effects=[WarmFront(size=size, spacing=spacing)]),
        "OCFNT": dict(color="#7b2d8e", lw=2.2,
                      path_effects=[OccludedFront(size=size, spacing=spacing)]),
        "STNRY": dict(color="#d62728", lw=2.2,
                      path_effects=[StationaryFront(size=size, spacing=spacing)]),
        "TROF":  dict(color="#e08a00", lw=2.0, linestyle=(0, (6, 4)),
                      path_effects=[]),
    }


def plot_features(ax, df, do_smooth=True):
    styles = front_styles()
    for _, r in df.iterrows():
        f = r.feature
        if f in ("HIGH", "LOW"):
            col = "#1f4fd8" if f == "HIGH" else "#d62728"
            x, y = r.geometry.x, r.geometry.y
            ax.text(x, y, "H" if f == "HIGH" else "L", transform=PC, color=col,
                    fontsize=26, fontweight="bold", ha="center", va="center",
                    zorder=6, clip_on=True,
                    path_effects=[pe.withStroke(linewidth=3, foreground="white")])
            ax.text(x, y - 1.35, f"{int(r.strength)}", transform=PC, color=col,
                    fontsize=11, fontweight="bold", ha="center", va="top",
                    zorder=6, clip_on=True,
                    path_effects=[pe.withStroke(linewidth=3, foreground="white")])
        else:
            xs, ys = r.geometry.xy
            x, y = smooth(list(xs), list(ys)) if do_smooth else (np.array(xs), np.array(ys))
            ax.plot(x, y, transform=PC, zorder=5, **styles[f])


def draw_legend(fig, keys=("COLD", "WARM", "OCFNT", "STNRY", "TROF")):
    """مفتاح الرموز بالعربية (أسفل اليمين) للأنواع المطلوبة فقط."""
    names = {"COLD": "جبهة باردة", "WARM": "جبهة دافئة", "OCFNT": "جبهة مغلقة",
             "STNRY": "جبهة ثابتة", "TROF": "محور منخفض جوي"}
    items = [(names[k], k) for k in keys]
    rows = len(items) + 1
    lax = fig.add_axes([0.745, 0.115, 0.20, 0.0392 * rows])
    lax.set_xlim(0, 1); lax.set_ylim(0, rows * 1.17); lax.axis("off")
    lax.patch.set_visible(False)
    lax.add_patch(plt.Rectangle((0, 0), 1, rows * 1.17, transform=lax.transData, fc="white",
                                ec="#9aa0a8", lw=0.8, alpha=0.93, zorder=0))
    st = front_styles(size=5, spacing=1.0)
    for i, (label, key) in enumerate(items):
        y = rows * 1.17 - 0.75 - i * 1.17
        x = np.linspace(0.06, 0.40, 60)
        lax.plot(x, np.full_like(x, y), zorder=3, **st[key])
        lax.text(0.94, y, ar(label), ha="right", va="center", fontsize=10)
    lax.text(0.10, 0.65, "H", color="#1f4fd8", fontsize=17, fontweight="bold",
             ha="center", va="center")
    lax.text(0.30, 0.65, "L", color="#d62728", fontsize=17, fontweight="bold",
             ha="center", va="center")
    lax.text(0.94, 0.65, ar("مرتفع / منخفض (hPa)"), ha="right", va="center", fontsize=10)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bulletin", nargs="?",
                    default=os.path.join(HERE, "me_surface_bulletin_20261215_1800.txt"))
    ap.add_argument("-o", "--out", default=os.path.join(HERE, "middle_east_fronts.png"))
    ap.add_argument("--dpi", type=int, default=160)
    a = ap.parse_args()

    df = parse_bulletin(a.bulletin)
    valid = df["valid"].iloc[0]
    countries, res = load_countries()

    proj = ccrs.LambertConformal(central_longitude=45, central_latitude=27,
                                 standard_parallels=(20, 38))
    fig = plt.figure(figsize=(11, 8.6), dpi=a.dpi)
    ax = fig.add_axes([0.05, 0.10, 0.90, 0.78], projection=proj)
    make_base_map(ax, countries)
    plot_features(ax, df)
    draw_legend(fig)

    fig.text(0.5, 0.945, ar("تحليل الجبهات السطحية – الشرق الأوسط"), ha="center",
             fontsize=19, fontweight="bold")
    fig.text(0.5, 0.905,
             ar(f"الصلاحية: {valid:%d/%m/%Y} – {valid:%H}:00 UTC   |   تحليل توضيحي ببيانات مصطنعة"),
             ha="center", fontsize=11, color="#4b5563")
    fig.text(0.05, 0.035,
             f"MetPy {__import__('metpy').__version__} · Cartopy · Natural Earth {res}"
             "  —  Illustrative synthetic analysis, not an operational product",
             fontsize=8, color="#6b7280")
    fig.savefig(a.out, dpi=a.dpi, facecolor="white")
    print("saved", a.out, "| features:", df.feature.value_counts().to_dict())


if __name__ == "__main__":
    main()

"""مصدر ثانٍ: ECMWF IFS (البيانات المفتوحة، 0.25°) — **لم يُختبر على بيانات حية**.

لم يكن المضيف data.ecmwf.int متاحاً من بيئة التطوير، لذا الكود هنا مكتوب وفق توثيق الحزمة
`ecmwf-opendata` ومختبَر منطقياً فقط (اختبار الإجماع على جبهات مصطنعة). جرّبه محلياً أو في
GitHub Actions، وأبلغ عن أي خطأ.

    python plot_gfs_analysis.py ...    # GFS كالمعتاد
    python -c "import ifs_source as i; a=i.analyse_ifs(); print(a.fronts)"
"""
import datetime as dt
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr

import fronts_auto as fa
import fronts_core as fc
import regional as rg

PARAMS_SFC = ["msl", "sp"]
PARAMS_PL = ["t", "r", "u", "v"]


def latest_ifs_cycle(now=None):
    now = now or dt.datetime.now(dt.timezone.utc)
    t = now - dt.timedelta(hours=8)                      # IFS تتأخر ~7–9 ساعات
    return t.replace(hour=t.hour // 12 * 12, minute=0, second=0, microsecond=0, tzinfo=None)


def fetch_ifs(cycle, fhr=0, level=850, cache=None):
    from ecmwf.opendata import Client
    cache = cache or fc.CACHE
    os.makedirs(cache, exist_ok=True)
    base = "ifs_%s_f%03d" % (cycle.strftime("%Y%m%d%H"), fhr)
    sfc, pl = (os.path.join(cache, base + s) for s in ("_sfc.grib2", "_pl%d.grib2" % level))
    cl = Client(source="ecmwf")
    kw = dict(date=cycle.strftime("%Y%m%d"), time=cycle.hour, step=fhr, stream="oper", type="fc")
    if not os.path.exists(sfc):
        cl.retrieve(param=PARAMS_SFC, target=sfc, **kw)
    if not os.path.exists(pl):
        cl.retrieve(param=PARAMS_PL, levtype="pl", levelist=[level], target=pl, **kw)
    return sfc, pl


def _orog_on(lon, lat):
    """تضاريس GFS المخزّنة محلياً مُسقطة على شبكة IFS (الشبكتان 0.25°)."""
    fs = sorted(glob.glob(os.path.join(fc.CACHE, "gfs_*.grib2")))
    if not fs:
        return np.zeros((len(lat), len(lon)))
    d = xr.open_dataset(fs[-1], engine="cfgrib", backend_kwargs={
        "indexpath": "", "filter_by_keys": {"typeOfLevel": "surface"}})
    return d.orog.interp(latitude=lat, longitude=lon, method="nearest").values


def analyse_ifs(cycle=None, fhr=0, level=850, **kw):
    cycle = cycle or latest_ifs_cycle()
    sfc, pl = fetch_ifs(cycle, fhr, level)
    ds = xr.open_dataset(sfc, engine="cfgrib", backend_kwargs={
        "indexpath": "", "filter_by_keys": {"typeOfLevel": "meanSea"}})
    dsp = xr.open_dataset(sfc, engine="cfgrib", backend_kwargs={
        "indexpath": "", "filter_by_keys": {"typeOfLevel": "surface"}})
    di = xr.open_dataset(pl, engine="cfgrib", backend_kwargs={
        "indexpath": "", "filter_by_keys": {"typeOfLevel": "isobaricInhPa"}})
    box = dict(latitude=slice(fc.BOX["toplat"], fc.BOX["bottomlat"]),
               longitude=slice(fc.BOX["leftlon"], fc.BOX["rightlon"]))
    ds, dsp, di = ds.sel(**box), dsp.sel(**box), di.sel(**box)
    ds, dsp, di = [d.sortby("latitude") for d in (ds, dsp, di)]
    lon, lat = ds.longitude.values.astype(float), ds.latitude.values.astype(float)
    p = ds.msl.values / 100.0
    valid = pd.Timestamp(ds.valid_time.values).to_pydatetime()
    orog = _orog_on(lon, lat)
    centers = fc.find_centers(lon, lat, p, orog)
    centers["valid"] = valid
    fronts = fa.detect_fronts(lon, lat, di.t.values, di.r.values, di.u.values, di.v.values,
                              dsp.sp.values / 100.0, level=float(level), valid_time=valid,
                              **{k: v for k, v in kw.items()
                                 if k in ("sigma_deg", "gmin", "gtheta_min", "min_len_km", "min_lat")})
    troughs = rg.detect_troughs(lon, lat, p, orog, valid_time=valid)
    return fc.Analysis("IFS", cycle, fhr, valid, lon, lat, p, centers, fronts, troughs,
                       dict(level=level), surges=[])

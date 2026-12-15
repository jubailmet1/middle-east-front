# Middle East Surface Fronts — رسم الجبهات السطحية للشرق الأوسط

Reproduces the idea of MetPy's [Plotting Surface Analysis](https://unidata.github.io/MetPy/dev/examples/plots/Plotting_Surface_Analysis.html)
example for the Middle East: decode a text surface-analysis bulletin (WPC CODSUS style) and draw
highs, lows, troughs and fronts with traditional meteorological symbols (MetPy `ColdFront`, `WarmFront`, ...).

![example](example_middle_east_fronts.png)

> The bundled bulletin is **synthetic / illustrative**, not an operational analysis.

## Why a custom parser?
MetPy's `parse_wpc_surface_bulletin` assumes western longitudes (North America). This project
uses the same bulletin structure but each coordinate carries an `E`/`W` suffix:

```
SURFACE PROG VALID 121518Z 2026        # MMDDHH
HIGHS 1036 4350620E 1026 2900240E      # pressure, then positions
COLD  3500320E 3300295E 3150265E ...   # front points
```
`3500325E` = 35.0°N, 32.5°E (lat `DD.D` + lon `DDD.D` + hemisphere).
Features: `HIGHS LOWS COLD WARM STNRY OCFNT TROF`.

## Usage
```bash
pip install -r requirements.txt
python plot_me_fronts.py                      # bundled sample bulletin
python plot_me_fronts.py my_bulletin.txt -o out.png
```
Base map: Natural Earth 50m via Cartopy when online; otherwise the bundled 110m country shapefile in `medata/`
(public-domain Natural Earth data, as shipped with geopandas 0.14).

Arabic labels rely on matplotlib ≥ 3.10 text shaping (raqm).

## Real data: GFS sea-level pressure + centres (`plot_gfs_analysis.py`)
Downloads a small GRIB subset (PRMSL + terrain height, ~200 KB) of the latest NOAA/NCEP GFS 0.25° cycle
from [NOMADS](https://nomads.ncep.noaa.gov), draws isobars, detects highs/lows, and optionally overlays
**hand-drawn fronts** from a bulletin file.

![gfs](example_gfs_middle_east.png)

```bash
python plot_gfs_analysis.py                         # latest cycle, analysis (f000)
python plot_gfs_analysis.py --fhr 24                # +24 h forecast
python plot_gfs_analysis.py --cycle 2026121506      # specific cycle (UTC)
python plot_gfs_analysis.py --fronts my_fronts.txt  # your fronts over real pressure
```
Notes:
- Fronts are **not** derived from GFS; the analyst draws them (bulletin format above). Pressure and centres are real model data.
- Centres need ≥1.5 hPa prominence over the surrounding 10° and are skipped over terrain >1000 m
  (reduced sea-level pressure is unreliable there). Broad ridges without a closed centre give no "H".
- Needs network access to `nomads.ncep.noaa.gov`. GRIB reading uses `cfgrib`/`eccodes`
  (on Windows, `conda install -c conda-forge eccodes cfgrib` is the easiest route).

## License
MIT — see [LICENSE](LICENSE). The bundled country outlines are public-domain Natural Earth data.

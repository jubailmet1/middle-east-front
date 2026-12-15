# Middle East Surface Fronts — رسم الجبهات السطحية للشرق الأوسط

Reproduces the idea of MetPy's [Plotting Surface Analysis](https://unidata.github.io/MetPy/dev/examples/plots/Plotting_Surface_Analysis.html)
example for the Middle East: decode a text surface-analysis bulletin (WPC CODSUS style) and draw
highs, lows, troughs and fronts with traditional meteorological symbols (MetPy `ColdFront`, `WarmFront`, ...).

![example](example_middle_east_fronts.png)

> The bundled bulletin is **synthetic / illustrative**, not an operational analysis.

## Bulletin format (manual fronts)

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

## Automatic fronts from real GFS data (`plot_gfs_analysis.py`)
Downloads a small GRIB subset (~1 MB) of the latest NOAA/NCEP GFS 0.25° cycle from
[NOMADS](https://nomads.ncep.noaa.gov), then draws isobars, detects highs/lows and **detects fronts automatically**
with the Thermal Front Parameter (Renard & Clarke 1965; Hewson 1998) on 850 hPa fields:

1. τ = wet-bulb potential temperature θw (MetPy), lightly smoothed (σ≈0.75°); terrain where 850 hPa is underground is masked.
2. Front line = ridge of the gradient: `∇|∇τ|·n̂ = 0` with `∂/∂n < 0`, where `|∇θw| ≥ 2.5 K/100 km` **and** the dry
   θ gradient `≥ 1.5 K/100 km` (rejects pure moisture/dry lines). Sub-grid contours, smoothed.
3. Type from the wind component normal to the front: toward warm air → **cold**, toward cold air → **warm**, ~0 → **stationary**.
   A long line is split into runs of one type; symbols are oriented toward the front's motion.

![gfs](example_gfs_middle_east.png)
*Real example: GFS analysis 2026-12-13 00Z — cold front trailing from the Black Sea low, and one at the Central-Asian high.*

```bash
python plot_gfs_analysis.py                          # latest cycle, analysis, auto fronts
python plot_gfs_analysis.py --fhr 24                 # +24 h forecast
python plot_gfs_analysis.py --cycle 2026121300       # specific cycle (UTC)
python plot_gfs_analysis.py --save-bulletin out.txt  # also save centres + fronts as an editable bulletin
python plot_gfs_analysis.py --fronts out.txt         # re-plot your edited fronts instead of the automatic ones
python plot_gfs_analysis.py --no-fronts              # pressure + centres only
python plot_gfs_analysis.py --gmin 2 --gtheta 1.2 --min-len 400   # more sensitive detection
```
Workflow: let it detect → `--save-bulletin` → fix/add/delete fronts in the text file → re-plot with `--fronts`.
`examples/auto_bulletin_20261213_00Z.txt` shows the saved format (9-digit coordinates = hundredths of a degree).

**Known limits (be critical of the output):**
- Not validated against official analyses; treat as a *first guess* for an analyst, not an operational product.
- **No occluded fronts or troughs** are detected. Weak/quiet days correctly produce few or no fronts.
- Fronts over high ground (Anatolian/Iranian plateaus, Ethiopian highlands) are masked where 850 hPa is underground; south of 18°N is skipped.
- Highs/lows need ≥1.5 hPa prominence over the surrounding 10° and are skipped over terrain >1000 m. Broad ridges give no "H".
- Needs network access to `nomads.ncep.noaa.gov` (and `naturalearth.s3.amazonaws.com` for the 50 m base map). GRIB reading uses
  `cfgrib`/`eccodes` (on Windows: `conda install -c conda-forge eccodes cfgrib`).

## License
MIT — see [LICENSE](LICENSE). The bundled country outlines are public-domain Natural Earth data.

# Methods

## Data
NOAA/NCEP GFS 0.25° via NOMADS grib filter (subregion 5–85°E, −5–55°N): MSLP, surface pressure, 10 m wind, and T, RH, u, v, Z on pressure levels.

## Pressure centres
Smoothed MSLP extrema with ≥ 1.5 hPa prominence in a 10° neighbourhood, away from data edges, inside the map frame, over terrain < 1000 m.

## Fronts (Thermal Front Parameter)
τ = wet-bulb potential temperature θw at 850 hPa (Renard & Clarke 1965 for the TFP; Hewson 1998 for the locating variable and thresholds' philosophy).
Front line: Ψ = ∇|∇τ| · n̂ = 0 with ∂Ψ/∂n < 0 (contour extraction on a masked field).
Gates: |∇θw| ≥ 2.5 K/100 km; dry θ gradient ≥ 1.5 K/100 km (rejects moisture-only gradients, which θe produced); latitude ≥ 18°N; length ≥ 500 km; terrain mask where surface pressure < level + 30 hPa.
Type from the wind component along n̂ (cold/warm/stationary), median-filtered, merged into runs ≥ 300 km. Symbols point to the direction of motion.
`--mode agl` interpolates to 800 m AGL with an elevation-slope correction; on 4 test cases it did not improve results and is noisier.

## Trough axes (experimental)
Gaussian-smoothed MSLP (σ = 1°); Hessian largest eigenvalue λ1 ≥ 0.6 hPa/(100 km)²; non-maximum suppression across the principal-curvature direction; connected components ≥ 600 km, slender (σ2/σ1 ≤ 0.25); masked over terrain > 1500 m. Not validated; MSLP reduction over high terrain can create artefact axes.

## NW surge (experimental)
10 m wind from 270–360° with speed ≥ 10 m/s inside 44–60°E, 22–32.5°N; smoothed mask contoured at 0.5.

## Evaluation
Length-weighted: POD = share of reference length within tol of an automatic front of the same type; SR = share of automatic length within tol of a reference front; CSI = 1/(1/POD + 1/SR − 1). Default tol 250 km (as in the literature for WPC-based studies). Cases marked "no fronts" count every automatic front as false alarm.

## Known limits
No occluded fronts, dust fronts or sea-breeze fronts. No validation yet. Single model. See README.

## References
Renard & Clarke (1965), Mon. Wea. Rev.; Hewson (1998), Meteorol. Appl.; Lagerquist et al. (2019), Mon. Wea. Rev. (CNN fronts vs WPC); Niebler et al. (2022); Biard & Kunkel (2019).
Please check the exact citation details before formal use.

## Draft mode (workflow)
The daily run and review cases use *draft* thresholds (|∇θw| ≥ 1.8, dry θ ≥ 1.0 K/100 km, length ≥ 400 km): high recall, many expected false alarms, which the analyst removes or keeps in the editor. The strict set is stored as `fronts_strict`. `evaluate.py --field fronts|fronts_strict` scores either, so thresholds can later be tuned against the analyst's corrections.

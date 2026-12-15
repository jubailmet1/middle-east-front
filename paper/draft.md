# DRAFT — A human-in-the-loop framework for surface-front analysis over the Middle East

*Status: outline with placeholders. No results have been obtained yet; every XX below must be filled from `evaluate.py` output on a real reference set. Do not submit before that.*

## Abstract
The Middle East lacks routinely published surface front analyses. We present an open-source framework combining (i) objective thermal-front-parameter detection on GFS, (ii) experimental trough-axis detection, (iii) a browser editor for analysts to correct analyses, and (iv) length-weighted verification (POD/SR/CSI). On N = XX winter cases analysed by K = XX analysts, the automatic fronts reach POD = XX, SR = XX, CSI = XX at a 250 km tolerance; inter-analyst CSI is XX.

## 1 Introduction
Gap in regional front analysis; reasons (sparse observations, orography, institutional); prior art: WPC/UKMO analyses, Hewson 1998, Lagerquist 2019, Niebler 2022.

## 2 Data and methods
See docs/METHODS.md. Describe the reference-building protocol (case selection, analyst instructions, blind vs. shown automatic fronts).

## 3 Results (to fill)
3.1 Inter-analyst agreement. 3.2 Automatic vs. reference per front type. 3.3 Sensitivity to thresholds, isobaric vs AGL. 3.4 Two-model consensus. 3.5 Case studies incl. failures (Zagros-foothill trough artefacts, plateau masking).

## 4 Discussion and limits
## 5 Data and code availability
Code: https://github.com/jubailmet1/middle-east-front (MIT); archive DOI: 10.5281/zenodo.25246476 (v0.2.0, Zenodo).

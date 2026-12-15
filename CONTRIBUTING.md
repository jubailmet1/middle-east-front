# Contributing / المساهمة

The most valuable contribution is **analyst reference data**, not code.

## 1. Build the reference set (30–50 winter cases)
1. Open the editor (`docs/review/index.html` via GitHub Pages or `python -m http.server`).
2. Pick a case, correct the automatic fronts (move, add, delete, change type, flip side). Use **"no fronts"** when there are none — essential for false-alarm statistics.
3. Enter your name, press *Save & download*, and add the `ref_*.json` to `refs/<your-name>/` via pull request (or send it to the maintainer).
4. Two independent analysts on the same cases lets us measure inter-analyst agreement, which bounds how good any algorithm can look.

## 2. Evaluate
`python evaluate.py --refs refs/<your-name> --out docs/EVALUATION.md`

## 3. Code
- Python >= 3.11, `pytest -q tests` must pass; add a test for every bug fix.
- Do not claim accuracy that was not measured. Keep the "experimental" labelling.
- Data licensing: only contribute data you may share (GFS/ECMWF open data are fine).

Arabic and English issues/PRs are both welcome.

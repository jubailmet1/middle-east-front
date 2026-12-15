"""إجماع نموذجين: جبهة «مؤكَّدة» إن وُجدت لدى النموذجين بنفس النوع ضمن مسافة تسامح.

    from consensus import consensus
    out = consensus(an_gfs.fronts, an_ifs.fronts, tol_km=250)
    out.agreed      # جبهات GFS التي أيّدها IFS (لكل جبهة 'agree' = نسبة الطول المؤيَّد)
    out.only_a / out.only_b
"""
import dataclasses

import numpy as np
import pandas as pd
from shapely.geometry import LineString

KM = 111.195


def _xy(g, n=60):
    d = np.linspace(0, g.length, n)
    pts = np.array([g.interpolate(x).coords[0] for x in d])
    return np.column_stack([pts[:, 0] * KM * np.cos(np.deg2rad(pts[:, 1])), pts[:, 1] * KM])


def _agree(a, b, tol_km):
    """نسبة طول الخط a القريبة (≤tol) من الخط b."""
    pa, pb = _xy(a), _xy(b)
    d = np.sqrt(((pa[:, None, :] - pb[None, :, :]) ** 2).sum(-1)).min(1)
    return float((d <= tol_km).mean())


@dataclasses.dataclass
class Consensus:
    agreed: pd.DataFrame
    only_a: pd.DataFrame
    only_b: pd.DataFrame


def consensus(a, b, tol_km=250.0, min_agree=0.5, same_type=True):
    keep_a, keep_b, ag = [], set(), []
    for i, ra in a.iterrows():
        best = 0.0
        for j, rb in b.iterrows():
            if same_type and ra.feature != rb.feature:
                continue
            s = 0.5 * (_agree(ra.geometry, rb.geometry, tol_km) + _agree(rb.geometry, ra.geometry, tol_km))
            if s >= min_agree and s > best:
                best = s
                keep_b.add(j)
        ag.append(best)
    a = a.copy(); a["agree"] = ag
    agreed = a[a.agree >= min_agree]
    only_a = a[a.agree < min_agree]
    only_b = b[~b.index.isin(keep_b)]
    return Consensus(agreed, only_a, only_b)

"""Datum-safe evaluation for new comparisons; historical ``scoring`` is unchanged.

Inputs are in one declared displacement geometry and millimetres. Quality flags
and excluded intervals must be supplied by the caller, rather than inferred from
the scores. This module does not fit offsets, fill truth, or connect radar gaps.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .scoring import Protocol, chain, detrended_stats, guard_lockbox, increment_stats


def load_protocol(path: str | Path) -> Protocol:
    """An explicit protocol is mandatory; a missing path never falls back."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"publication protocol does not exist: {path}")
    return Protocol.load(path)


def _interval_mask(t1, t2, intervals):
    hit = np.zeros(len(t1), dtype=bool)
    for a, b in intervals:
        a, b = pd.to_datetime([a, b], utc=True)
        if a > b:
            raise ValueError("excluded interval starts after it ends")
        hit |= (t1 <= b) & (t2 >= a)
    return hit


def audit_pairs(pairs, truth, quality, protocol, estimate_columns, *, excluded_intervals,
                lockbox=False):
    """Keep every pair with explicit eligibility reasons and endpoint truth.

    Truth samples are nearest within 31 minutes (the hourly cube convention).
    ``quality`` must be a boolean Series with exactly the truth index. A missing
    quality flag is invalid. Excluded intervals include filled stretches as well
    as the protocol's datum breaks; touching an interval excludes the pair.
    """
    if not isinstance(truth.index, pd.DatetimeIndex) or truth.index.tz is None:
        raise ValueError("truth requires a timezone-aware DatetimeIndex")
    if truth.index.has_duplicates or not truth.index.is_monotonic_increasing:
        raise ValueError("truth index must be unique and increasing")
    if not quality.index.equals(truth.index) or not pd.api.types.is_bool_dtype(quality.dtype):
        raise ValueError("quality must be boolean and have exactly the truth index")
    if not estimate_columns or len(set(estimate_columns)) != len(estimate_columns):
        raise ValueError("provide distinct estimate column names")
    p = pairs.copy().reset_index(drop=True)
    if "track" in p and p.track.nunique() > 1:
        raise ValueError("score tracks separately")
    for col in ("t1", "t2"):
        p[col] = pd.to_datetime(p[col], utc=True)
    if p[["t1", "t2"]].isna().any().any() or (p.t2 <= p.t1).any():
        raise ValueError("each pair needs increasing finite endpoints")
    if p.duplicated(["t1", "t2"]).any():
        raise ValueError("duplicate pairs: score radar units separately")
    guard_lockbox(pd.concat([p.t1, p.t2]), protocol, lockbox)
    for side in ("t1", "t2"):
        idx = pd.DatetimeIndex(p[side])
        p[f"truth_{side}_mm"] = truth.reindex(idx, method="nearest", tolerance="31min").to_numpy()
        p[f"quality_{side}"] = quality.reindex(idx, method="nearest", tolerance="31min").fillna(False).to_numpy(bool)
    p["truth_missing"] = ~np.isfinite(p[["truth_t1_mm", "truth_t2_mm"]]).all(axis=1)
    p["truth_qc_invalid"] = ~(p.quality_t1 & p.quality_t2)
    p["excluded_interval"] = _interval_mask(p.t1, p.t2, [*protocol.datum_breaks, *excluded_intervals])
    p["truth_eligible"] = ~(p.truth_missing | p.truth_qc_invalid | p.excluded_interval)
    p["truth_inc_mm"] = p.truth_t2_mm - p.truth_t1_mm
    for col in estimate_columns:
        p[f"available_{col}"] = np.isfinite(pd.to_numeric(p[col], errors="raise"))
    p["common_support"] = p.truth_eligible & p[[f"available_{c}" for c in estimate_columns]].all(axis=1)
    return p


def winter_steps(c, protocol):
    """Retain unscorable winters and their reason, with no invented step error."""
    c = c.sort_values("time").dropna(subset=["truth", "est"]).copy()
    c["datum"] = protocol.datum(c.time)
    out = []
    m0, m1 = protocol.season_months
    s0, s1 = protocol.spring_window
    for year in sorted(c.time.dt.year.unique()):
        a = c[(c.time.dt.year == year) & c.time.dt.month.between(m0, m1)]
        b = c[(c.time.dt.year == year + 1) & c.time.dt.month.between(s0, s1)]
        if a.empty or b.empty:
            continue
        a, b = a.iloc[-1], b.iloc[0]
        same_segment, same_datum = a.seg == b.seg, a.datum == b.datum
        scorable = same_segment and same_datum
        out.append({"winter": f"{year}/{str(year + 1)[2:]}", "from": a.time, "to": b.time,
                    "same_segment": same_segment, "same_datum": same_datum, "scorable": scorable,
                    "reason": "ok" if scorable else "disconnected segment" if not same_segment else "datum break",
                    "truth_change_mm": b.truth - a.truth if same_datum else np.nan,
                    "estimate_change_mm": b.est - a.est if scorable else np.nan,
                    "difference_mm": (b.est - a.est) - (b.truth - a.truth) if scorable else np.nan})
    return pd.DataFrame(out)


def score(pairs, truth, quality, protocol, estimate_columns, *, excluded_intervals, lockbox=False):
    """Native/common increment scores plus connected, datum-safe level diagnostics.

    Level errors and net changes retain accumulation. Separately named detrended
    statistics describe shape only. Levels are never pooled across segments or
    datums. Native coverage is retained even when a candidate lacks common dates.
    """
    p = audit_pairs(pairs, truth, quality, protocol, estimate_columns,
                    excluded_intervals=excluded_intervals, lockbox=lockbox)
    increments, levels, winters = [], [], []
    for col in estimate_columns:
        native = p.truth_eligible & p[f"available_{col}"]
        for support, keep in (("native", native), ("common", p.common_support)):
            q = p[keep]
            increments.append({"estimate": col, "support": support, "input_pairs": len(p),
                               "truth_eligible_pairs": int(p.truth_eligible.sum()),
                               **increment_stats(q.truth_inc_mm, q[col])})
        q = p[native].sort_values("t1")
        if q.empty:
            continue
        c = chain(q, col)
        endpoints = pd.concat([q.set_index("t1").truth_t1_mm, q.set_index("t2").truth_t2_mm])
        c["truth"] = c.time.map(endpoints.groupby(level=0).first())
        c["datum"] = protocol.datum(c.time)
        for (seg, datum), g in c.groupby(["seg", "datum"]):
            views = [("connected span", g)]
            m0, m1 = protocol.season_months
            for year, season in g[g.time.dt.month.between(m0, m1)].groupby(g.time.dt.year):
                views.append((f"season {year}", season))
            for view, d in views:
                if len(d) < protocol.min_epochs:
                    continue
                tr = d.truth.to_numpy() - d.truth.iloc[0]
                es = d.est.to_numpy() - d.est.iloc[0]
                levels.append({"estimate": col, "support": "native", "view": view, "segment": seg,
                               "datum": datum, "start": d.time.iloc[0], "end": d.time.iloc[-1],
                               "rmse_level_mm": float(np.sqrt(np.mean((es - tr) ** 2))),
                               "truth_net_change_mm": tr[-1], "estimate_net_change_mm": es[-1],
                               "net_change_error_mm": es[-1] - tr[-1],
                               **detrended_stats(d.time, tr, es)})
        w = winter_steps(c, protocol)
        if not w.empty:
            w.insert(0, "estimate", col)
            winters.append(w)
    return {"pairs": p, "increments": pd.DataFrame(increments), "levels": pd.DataFrame(levels),
            "winters": pd.concat(winters, ignore_index=True) if winters else pd.DataFrame()}

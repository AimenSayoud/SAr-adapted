"""Spatially excluded raft/edge reconstruction; no field inputs are bundled."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .fusion3 import ou_increment_smoother


def excluded_cells(rows, cols, target, *, buffer=1, block_cells=5):
    """Exclude the entire geometric block and Chebyshev buffer, not its mat bbox."""
    rows, cols, target = np.asarray(rows), np.asarray(cols), np.asarray(target, bool)
    if not target.any():
        raise ValueError("target block is empty")
    rb, cb = rows[target] // block_cells, cols[target] // block_cells
    if np.unique(rb).size != 1 or np.unique(cb).size != 1:
        raise ValueError("target does not belong to one fixed block")
    r0, c0 = int(rb[0] * block_cells), int(cb[0] * block_cells)
    return ((rows >= r0 - buffer) & (rows < r0 + block_cells + buffer)
            & (cols >= c0 - buffer) & (cols < c0 + block_cells + buffer))


def geometric_masks(pixels, block, buffer):
    target = pixels.zone.eq(1).to_numpy() & pixels.block.eq(block).to_numpy()
    excluded = excluded_cells(pixels.row, pixels.col, target, buffer=buffer)
    mat = pixels.zone.eq(1).to_numpy() & ~excluded
    hard = pixels.hard.eq(1).to_numpy() & ~excluded
    stable = pixels.stable.eq(1).to_numpy() & ~pixels.hard.eq(1).to_numpy() & ~excluded
    if mat.sum() < 50 or hard.sum() < 3:
        raise ValueError("insufficient separated training/reference geometry")
    assert not (excluded & (mat | hard | stable)).any()
    return {"target": target, "excluded": excluded, "mat": mat, "hard": hard, "stable": stable}


def referenced_observations(unw, up, conncomp, hard_mask, wavelength_mm):
    """One independently referenced LOS/vertical observation per pair and cell."""
    unw, up = np.asarray(unw, float), np.asarray(up, float)
    valid = np.isfinite(unw) & (np.asarray(conncomp) > 0) & np.isfinite(up) & (up > 0) & (up <= 1)
    hard = np.where(valid[:, hard_mask], unw[:, hard_mask], np.nan)
    count = np.isfinite(hard).sum(axis=1)
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        ref = np.nanmedian(hard, axis=1)
    ref[count < 3] = np.nan
    los = np.where(valid, -(unw - ref[:, None]) * wavelength_mm / (4 * np.pi), np.nan)
    return los, los / up, ref


def aggregate(y, mask, *, min_cells=50):
    v = np.asarray(y, float)[:, mask]
    count = np.isfinite(v).sum(axis=1)
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        value = np.nanmedian(v, axis=1)
    value[count < min_cells] = np.nan
    return value, count


def fit_shape(y, z, mask, all_mat_z, *, min_pairs=20, min_scale=.01):
    """Fit departures from a common median; equal total weight per training pair."""
    z = np.asarray(z, float)
    z_ref = float(np.median(z[mask]))
    med, count = aggregate(y, mask)
    usable = np.isfinite(med)
    if usable.sum() < min_pairs:
        raise ValueError("insufficient training pairs for shape")
    v = np.asarray(y, float)[usable][:, mask]
    m = med[usable, None]
    x = m * (z[mask] - z_ref)[None, :]
    keep = np.isfinite(v)
    weight = 1 / count[usable, None]
    denominator = np.sum(np.where(keep, weight * x ** 2, 0))
    if not np.isfinite(denominator) or denominator <= 0:
        raise ValueError("unidentifiable spatial coefficient")
    raw = float(np.sum(np.where(keep, weight * x * (v - m), 0)) / denominator)
    dz = np.asarray(all_mat_z, float) - z_ref
    lower = (min_scale - 1) / dz.max() if dz.max() > 0 else -np.inf
    upper = (min_scale - 1) / dz.min() if dz.min() < 0 else np.inf
    b = float(np.clip(raw, lower, upper))
    return {"b": b, "unconstrained_b": raw, "z_ref": z_ref,
            "boundary_hit": bool(b != raw), "training_pairs": int(usable.sum()),
            "training_cells": int(np.asarray(mask).sum())}


def reconstruct(pairs, median, obs_sigma, driver, g, tau, sigma_r, a_p6=1.):
    """Shared median observations, physical prior expressed at the fold reference."""
    nodes = pd.DatetimeIndex(sorted(set(pairs.t1) | set(pairs.t2)))
    days = (nodes - nodes[0]).total_seconds().to_numpy() / 86400
    i = nodes.get_indexer(pairs.t1)
    j = nodes.get_indexer(pairs.t2)
    w = driver.reindex(nodes.normalize()).to_numpy(float)
    if not np.isfinite(w).all() or not np.isfinite(a_p6) or a_p6 < .01 - 1e-12:
        raise ValueError("missing driver or invalid physical scale conversion")
    prior = g * w / a_p6
    residual, sd = ou_increment_smoother(days, i, j, np.asarray(median) - (prior[j] - prior[i]),
                                        np.asarray(obs_sigma), tau, sigma_r / a_p6)
    level = prior + residual
    return {"increment": level[j] - level[i], "prior_increment": prior[j] - prior[i],
            "level": level, "prior": prior, "sd": sd, "nodes": nodes}

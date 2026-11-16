"""Combined temporal-fusion and spatial-edge synthetic recovery demonstration.

Exercises the publication validation modules on deterministic synthetic inputs with
known data-generating parameters, including a uniform spatial null. Runs without
station data, external files, credentials or cloud jobs, and writes no files.
Numerical recovery on synthetic data verifies the mathematical implementation,
not field accuracy at Rzecin.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from insar_wetlands.publication_prior import fit_surface_prior, fit_water_driver
from insar_wetlands.spatial_raft import aggregate, fit_shape, geometric_masks, reconstruct
from insar_wetlands.spatial_scores import paired_intervals
from insar_wetlands.temporal_fusion_x150 import (
    driver_pair_increments,
    fit_zero_hydro_ou,
    paired_temporal_intervals,
    smooth_point_increments,
)
from insar_wetlands.transect_response import fit_response, joint_bootstrap


def _dense_gaussian_replay(
    pairs: pd.DataFrame,
    driver_series: pd.Series,
    g_mm_per_cm: float,
    tau_days: float,
    sigma_r_mm: float,
) -> np.ndarray:
    """Independent dense covariance-domain Gaussian conditioning check."""
    t1 = pd.DatetimeIndex(pd.to_datetime(pairs.t1, utc=True))
    t2 = pd.DatetimeIndex(pd.to_datetime(pairs.t2, utc=True))
    nodes = pd.DatetimeIndex(sorted(set(t1) | set(t2)))
    t_days = (nodes - nodes[0]).total_seconds().to_numpy(float) / 86400.0
    i = nodes.get_indexer(t1)
    j = nodes.get_indexer(t2)
    prior_nodes = (
        float(g_mm_per_cm) * driver_series.reindex(nodes.normalize()).to_numpy(float)
        if g_mm_per_cm != 0.0
        else np.zeros(len(nodes), dtype=float)
    )
    dt = np.abs(t_days[:, None] - t_days[None, :])
    c_r = (float(sigma_r_mm) ** 2) * np.exp(-dt / float(tau_days))
    m = len(pairs)
    d_mat = np.zeros((m, len(nodes)), dtype=float)
    d_mat[np.arange(m), i] = -1.0
    d_mat[np.arange(m), j] = 1.0
    obs_res = pairs.y_vert_mm.to_numpy(float) - (prior_nodes[j] - prior_nodes[i])
    s_mat = d_mat @ c_r @ d_mat.T + np.diag(pairs.sigma_vert_mm.to_numpy(float) ** 2)
    r_mean = c_r @ d_mat.T @ np.linalg.solve(s_mat, obs_res)
    h_nodes = prior_nodes + r_mean
    return h_nodes[j] - h_nodes[i]


def _synthetic_daily_and_temporal(seed: int = 1729) -> dict:
    """Run synthetic outer-year temporal fusion and ablation recovery."""
    rng = np.random.default_rng(seed)
    idx = pd.date_range("2021-01-01", "2022-12-31", freq="D", tz="UTC")
    n = len(idx)
    t_days = np.arange(n, dtype=float)

    rain = rng.gamma(shape=1.2, scale=2.0, size=n)
    pet = 1.2 + 1.0 * np.sin(2.0 * np.pi * (t_days - 90.0) / 365.25)

    w_true = np.zeros(n, dtype=float)
    w_true[0] = -15.0
    for t in range(1, n):
        w_true[t] = max(-45.0, w_true[t - 1] + 0.40 * rain[t - 1] - 0.55 * pet[t - 1] - 0.03 * (w_true[t - 1] + 45.0))

    g_true = 1.65
    ou_r = np.zeros(n, dtype=float)
    phi = np.exp(-1.0 / 24.0)
    sigma_r_true = 3.2
    step_sd = sigma_r_true * np.sqrt(1.0 - phi**2)
    for t in range(1, n):
        ou_r[t] = phi * ou_r[t - 1] + rng.normal(0.0, step_sd)
    h_true = g_true * w_true + ou_r

    daily = pd.DataFrame(
        {
            "rain_mm": rain,
            "pet_mm": pet,
            "wtd_cm": w_true + rng.normal(0.0, 0.25, size=n),
            "laser_mm": h_true + rng.normal(0.0, 0.20, size=n),
            "segment": np.zeros(n, dtype=int),
            "laser_valid": np.ones(n, dtype=bool),
        },
        index=idx,
    )

    test_year = 2022
    w_fold, w_sim, water_par = fit_water_driver(daily, excluded_year=test_year)
    surface_fit = fit_surface_prior(daily, excluded_year=test_year)
    zero_fit = fit_zero_hydro_ou(daily, excluded_year=test_year)

    nodes_12d_asc = pd.date_range("2022-03-01", "2022-11-26", freq="12D", tz="UTC")
    nodes_12d_desc = pd.date_range("2022-03-07", "2022-11-20", freq="12D", tz="UTC")

    rows = []
    for track, track_nodes in (("ascending", nodes_12d_asc), ("descending", nodes_12d_desc)):
        for k in range(len(track_nodes) - 1):
            t1, t2 = track_nodes[k], track_nodes[k + 1]
            dh_true = float(h_true[idx.get_loc(t2)] - h_true[idx.get_loc(t1)])
            miss = -28.0 if (k in (3, 9, 14, 19)) else 0.0
            noise = float(rng.normal(0.0, 1.6))
            obs = dh_true + miss + noise
            p_det = 0.15 if miss != 0.0 else 0.96
            sigma_base = 2.0
            rows.append(
                {
                    "track": track,
                    "pair": f"{t1:%Y%m%d}_{t2:%Y%m%d}",
                    "t1": t1,
                    "t2": t2,
                    "year": test_year,
                    "truth_eligible": True,
                    "truth_inc_mm": dh_true,
                    "y_vert_mm": obs,
                    "sigma_base_mm": sigma_base,
                    "sigma_vert_mm": sigma_base / max(p_det, 0.05),
                    "obs_usable": True,
                }
            )
    pairs = pd.DataFrame(rows)
    pairs_no_detect = pairs.assign(sigma_vert_mm=pairs["sigma_base_mm"])

    _, res_v3 = smooth_point_increments(
        pairs, w_fold, surface_fit["g_mm_per_cm"], surface_fit["tau_days"], surface_fit["sigma_r_mm"]
    )
    inc_dense = _dense_gaussian_replay(
        pairs, w_fold, surface_fit["g_mm_per_cm"], surface_fit["tau_days"], surface_fit["sigma_r_mm"]
    )
    _, res_no_detect = smooth_point_increments(
        pairs_no_detect, w_fold, surface_fit["g_mm_per_cm"], surface_fit["tau_days"], surface_fit["sigma_r_mm"]
    )
    _, res_no_hydro = smooth_point_increments(
        pairs, w_fold, 0.0, zero_fit["tau_days"], zero_fit["sigma_r_mm"]
    )

    dense_diff = float(np.max(np.abs(res_v3["increment_mm"] - inc_dense)))
    eval_df = pairs.assign(
        chain=pairs["y_vert_mm"],
        hydro_prior=driver_pair_increments(pairs.t1, pairs.t2, w_fold, surface_fit["g_mm_per_cm"]),
        v3_point_smoother=res_v3["increment_mm"],
        v3_no_detect=res_no_detect["increment_mm"],
        dual_track_no_hydro=res_no_hydro["increment_mm"],
    )

    comp, _ = paired_temporal_intervals(
        eval_df,
        years=[test_year],
        candidate_cols=["v3_point_smoother", "v3_no_detect", "dual_track_no_hydro", "hydro_prior"],
        comparator_cols=["chain", "v3_point_smoother"],
        days=28,
        draws=400,
        seed=seed,
        min_pairs=20,
        pool_years=True,
    )
    return {
        "seed": int(seed),
        "test_year": int(test_year),
        "g_true": g_true,
        "g_recovered": float(surface_fit["g_mm_per_cm"]),
        "tau_recovered": float(surface_fit["tau_days"]),
        "water_corr": float(np.corrcoef(w_true, w_sim.to_numpy(float))[0, 1]),
        "training_water_years": water_par["training_water_years"],
        "max_dense_smoother_diff_mm": dense_diff,
        "comparisons": comp,
    }


def _synthetic_transect_and_spatial(b_true: float, seed: int = 1729) -> dict:
    """Run synthetic transect response and out-of-block spatial edge vs uniform recovery."""
    rng = np.random.default_rng(seed)
    units = ["P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8_P9"]
    z_units = np.linspace(0.05, 0.95, len(units))
    t1 = pd.date_range("2021-05-01", periods=28, freq="6D", tz="UTC")

    transect_rows = []
    for track in ("ascending", "descending"):
        for k, dt in enumerate(t1):
            dw_base = 4.0 * np.sin(2.0 * np.pi * k / 14.0) + rng.normal(0.0, 0.6)
            for u, z_u in zip(units, z_units):
                dw = dw_base + rng.normal(0.0, 0.25)
                radar = 0.35 + (0.60 + b_true * z_u) * dw + rng.normal(0.0, 0.18)
                transect_rows.append(
                    {
                        "track": track,
                        "pair": f"P{k:02d}",
                        "t1": dt,
                        "unit": u,
                        "z": float(z_u),
                        "dwtd_cm": float(dw),
                        "radar_mm": float(radar),
                        "eligible": True,
                    }
                )
    t_df = pd.DataFrame(transect_rows)
    asc_fit = fit_response(t_df[t_df.track == "ascending"], units)
    boot_summary, _, _ = joint_bootstrap(t_df, units, days=28, draws=300, seed=seed, min_pairs=20, min_blocks=4)

    rows_g, cols_g = np.meshgrid(np.arange(20), np.arange(20), indexing="ij")
    rows_flat, cols_flat = rows_g.ravel(), cols_g.ravel()
    block_flat = (rows_flat // 5) * 4 + (cols_flat // 5)
    dist = np.minimum(
        np.minimum(rows_flat, 19 - rows_flat),
        np.minimum(cols_flat, 19 - cols_flat),
    ).astype(float) * 25.0
    z_grid = 1.0 - np.exp(-dist / 65.0)
    is_mat = (rows_flat >= 2) & (rows_flat < 18) & (cols_flat >= 2) & (cols_flat < 18)
    is_hard = ~is_mat & ((rows_flat + cols_flat) % 3 == 0)
    is_stable = ~is_mat & ~is_hard
    pixels = pd.DataFrame(
        {
            "row": rows_flat,
            "col": cols_flat,
            "block": block_flat,
            "zone": is_mat.astype(int),
            "hard": is_hard.astype(int),
            "stable": is_stable.astype(int),
            "z": z_grid,
        }
    )

    all_mat_z = pixels.loc[pixels.zone == 1, "z"].to_numpy(float)
    z_ref_global = float(np.median(all_mat_z))
    n_pairs = 24
    pair_t1 = pd.date_range("2021-05-01", periods=n_pairs, freq="6D", tz="UTC")
    pair_t2 = pair_t1 + pd.Timedelta(days=6)
    c_true = 6.0 * np.sin(np.linspace(0.2, 3.8 * np.pi, n_pairs))
    scale_true = 1.0 + b_true * (z_grid - z_ref_global)
    y_obs = c_true[:, None] * scale_true[None, :] + rng.normal(0.0, 0.35, size=(n_pairs, len(pixels)))

    nodes = pd.DatetimeIndex(sorted(set(pair_t1) | set(pair_t2)))
    driver = pd.Series(np.cumsum(np.r_[0.0, c_true]) / 1.5, index=nodes.normalize())
    pairs_meta = pd.DataFrame({"t1": pair_t1, "t2": pair_t2})

    candidate_blocks = sorted(pixels.loc[pixels.zone == 1, "block"].unique())
    stat_rows = []
    b_fits = []
    for blk in candidate_blocks:
        masks = geometric_masks(pixels, blk, buffer=1)
        shape = fit_shape(y_obs, z_grid, masks["mat"], all_mat_z, min_pairs=20)
        b_fits.append(shape["b"])
        med, _ = aggregate(y_obs, masks["mat"], min_cells=50)
        rec = reconstruct(
            pairs_meta,
            med,
            np.full(n_pairs, 0.35),
            driver,
            g=1.5,
            tau=20.0,
            sigma_r=2.5,
            a_p6=1.0,
        )
        c_hat = rec["increment"][:, None]
        z_t = z_grid[masks["target"]][None, :]
        y_t = y_obs[:, masks["target"]]
        pred_u = np.broadcast_to(c_hat, y_t.shape)
        pred_e = c_hat * (1.0 + shape["b"] * (z_t - shape["z_ref"]))
        for p_idx in range(n_pairs):
            stat_rows.append(
                {
                    "track": "ascending",
                    "year": 2021,
                    "block": int(blk),
                    "pair": f"P{p_idx:02d}",
                    "t1": pair_t1[p_idx],
                    "n_common": int(masks["target"].sum()),
                    "sse_uniform": float(np.sum((y_t[p_idx] - pred_u[p_idx]) ** 2)),
                    "sse_edge": float(np.sum((y_t[p_idx] - pred_e[p_idx]) ** 2)),
                }
            )
    stats_df = pd.DataFrame(stat_rows)
    spatial_summary, _ = paired_intervals(
        stats_df, [2021], days=28, draws=300, seed=seed, min_pairs=20, min_blocks=10
    )
    row = spatial_summary.iloc[0].to_dict()
    return {
        "seed": int(seed),
        "b_true": b_true,
        "transect_b_depth": float(asc_fit["b_depth"]),
        "transect_ci_low": float(boot_summary.loc[boot_summary.track == "ascending", "ci_low"].iloc[0]),
        "transect_ci_high": float(boot_summary.loc[boot_summary.track == "ascending", "ci_high"].iloc[0]),
        "spatial_b_mean": float(np.mean(b_fits)),
        "rmse_uniform_mm": float(row["rmse_uniform_mm"]),
        "rmse_edge_mm": float(row["rmse_edge_mm"]),
        "gain_mm": float(row["gain_mm"]),
        "relative_gain": float(row["relative_gain"]),
        "ci_low": float(row["ci_low"]),
        "ci_high": float(row["ci_high"]),
        "material_gain": bool(row["material_gain"]),
    }


def run_synthetic_bundle() -> dict:
    """Execute the deterministic temporal + spatial synthetic recovery suite."""
    temporal = _synthetic_daily_and_temporal(seed=1729)
    edge_positive = _synthetic_transect_and_spatial(b_true=0.45, seed=1729)
    edge_null = _synthetic_transect_and_spatial(b_true=0.0, seed=1729)
    return {
        "temporal": temporal,
        "spatial_edge_planted": edge_positive,
        "spatial_uniform_null": edge_null,
    }


def main() -> None:
    bundle = run_synthetic_bundle()
    t = bundle["temporal"]
    print(f"=== 1. Synthetic temporal fusion recovery (held-out year {t['test_year']}) ===")
    print(
        f"Planted g={t['g_true']:.3f}, recovered training-only g={t['g_recovered']:.3f}, "
        f"water-bucket correlation={t['water_corr']:.3f}, "
        f"sparse-vs-dense max diff={t['max_dense_smoother_diff_mm']:.2e} mm"
    )
    sub = t["comparisons"][t["comparisons"].comparator == "chain"]
    for r in sub.itertuples(index=False):
        print(
            f"  [{r.track}] {r.candidate} vs {r.comparator}: "
            f"RMSE {r.rmse_candidate_mm:.3f} vs {r.rmse_comparator_mm:.3f} mm "
            f"(gain {r.gain_mm:+.3f} mm, 95% CI [{r.ci_low:+.3f}, {r.ci_high:+.3f}], "
            f"material={r.material_gain})"
        )

    print("\n=== 2. Synthetic transect & spatial block ablation recovery ===")
    for desc, key in (
        ("Planted edge gradient", "spatial_edge_planted"),
        ("Uniform spatial null", "spatial_uniform_null"),
    ):
        s = bundle[key]
        print(
            f"  {desc} (b_true = {s['b_true']:.2f}): transect b_depth={s['transect_b_depth']:+.3f} "
            f"[{s['transect_ci_low']:+.3f}, {s['transect_ci_high']:+.3f}], "
            f"out-of-block b_mean={s['spatial_b_mean']:+.3f}, "
            f"RMSE uniform={s['rmse_uniform_mm']:.3f} mm vs edge={s['rmse_edge_mm']:.3f} mm "
            f"(gain={s['gain_mm']:+.3f} mm, material={s['material_gain']})"
        )
    print(
        "\nNote: Synthetic recovery verifies numerical and fold-isolation correctness "
        "under known data-generating assumptions; it is not measured field performance."
    )


if __name__ == "__main__":
    main()

# Architecture & Reproducibility Guide

For setup, external workspace boundaries and restricted-data prerequisites, see
[reproduction guidance](REPRODUCIBILITY.md). The [entry index](ENTRY_POINTS.md)
and [manuscript map](MANUSCRIPT_MAP.md) provide navigation without requiring the
private project ledger.

`SAr-adapted` implements a modular, test-first scientific pipeline for evaluating C-band Sentinel-1 InSAR over the **Rzecin poor-fen floating mat** (*Schwingmoor*, western Poland, 2017–2026).

---

## 1. Layered Design

1. **Multi-Sensor Data Cube (`src/insar_wetlands/cube/`, `pipelines/cube_build.py`)**
   - **`raw`**: Native-format acquisitions (ASF HyP3 Sentinel-1 burst interferograms on relative orbits 175 ascending and 22 descending, OPERA COMPASS coregistered SLCs, Planetary Computer `sentinel-1-rtc`, Sentinel-2 L2A, Landsat 8/9 C2 L2, GUGiK 1 m LiDAR & CIR orthophotos, Open-Meteo ERA5/ERA5-Land, IMGW synoptic stations, NISAR L2 GUNW).
   - **`silver`**: Sensor-level harmonised stacks on the common 40 m UTM Zone 33N (`EPSG:32633`) grid with sub-cell geometric relocation applied before resampling.
   - **`gold`**: Analysis-ready cubes joining radar observables, optical indices, dated canopy structure, meteorology, and quality flags.

2. **Sub-Cell Grid Relocation (`src/insar_wetlands/placement.py`)**
   - Corrects the half-cell pixel-centre vs upper-left tag convention in `hyp3_isce2` (`[-20 m, +20 m]`) and the half-pixel tag shift in Planetary Computer `sentinel-1-rtc` (`[+5 m, -5 m]`), verified against 1 m LiDAR canopy edges (`X-109`, `X-120`, `X-122`).

3. **Common Ground-Truth Scorer (`src/insar_wetlands/scoring.py`, `config/protocol.yaml`)**
   - Every candidate estimator is evaluated by the same protocol (`Protocol.load()`):
     - **Within-season skill**: RMS error, correlation, and slope against continuous `P6` surface-elevation laser measurements inside snow-free seasons (`May–November`) within single sensor-datum segments.
     - **Across-winter step**: Post-winter (`March–June`) level error across winters not interrupted by sensor re-levelling.
     - **Pairwise revisit contrast**: Block-bootstrapped correlation and phase-to-laser slope as a function of temporal baseline (`6 d`, `12 d`, `18–365 d`).

4. **Tested Processing Routes (`src/insar_wetlands/`)**
   - Multi-looked network inversions (`inversion/sbas_mintpy.py`, `inversion/isbas.py`, `inversion/phaselinking.py`).
   - Coregistered single-look complex (`CSLC`) persistent scatterers, SHP adaptive multilooking, and EVD phase linking (`slc_stats.py`, `experiments/slc_*`).
   - Moisture-phase / closure bias models (`phase_bias.py`, `phase_sim.py`, `experiments/bias_correction_x085.py`, `experiments/closure_x143.py`).
   - Consecutive 6-day chains and nested weather-driven winter re-levelling (`spams.py`, `v4.py`, `experiments/nested_winter_x135.py`).
   - Validation-led physically informed temporal and spatial reconstruction (`publication_scoring.py`, `publication_prior.py`, `transect_response.py`, `spatial_raft.py`, `spatial_scores.py`, `temporal_fusion_x150.py`).

5. **Execution Register (`config/register.yaml`, `src/insar_wetlands/register.py`)**
   - Declares every pipeline, experiment, input, output, and git code reference.
   - Validated automatically via `make check` (`python -m insar_wetlands.register check`).

---

## 2. Publication Validation & Reconstruction Formulation

The publication validation suite separates datum-safe evaluation, fold-isolated physical priors, point temporal smoothing, transect hydrological association, and spatially withheld block reconstruction:

1. **Datum-Safe Pair and Connected-Span Scoring (`src/insar_wetlands/publication_scoring.py`)**
   - Requires an explicit `Protocol` (`config/protocol.yaml`) with documented sensor datum-break windows and hourly endpoint matching without interpolation.
   - Any interferogram or connected span crossing a datum break or supplied filled truth interval is excluded (`d(t_1) = d(t_2)`).
   - Vertical projection uses pair-specific look geometry $y_k = \Delta d_{\text{LOS},k} / u_{\text{LOS},k}$, with vertical quarter-wave ambiguity diagnostic $|y_k - \Delta h_{\text{laser},k}| < \lambda / 4$ in `scoring.increment_stats` (distinct from the LOS detectability label $|\Delta d_{\text{LOS},k} - \Delta h_{\text{laser},k} u_{\text{LOS},k}| < \lambda / 8$ in `temporal_fusion_x150.fit_detectability_model`).
   - Reports both native candidate support and exact common pair support across compared candidates.

2. **Fold-Isolated Water-Storage Bucket and Ornstein–Uhlenbeck Surface Prior (`src/insar_wetlands/publication_prior.py`)**
   - For each held-out evaluation year $y$, a bounded daily meteorological bucket is calibrated strictly on training years $t \notin y$:
     $$W_{\text{sim}}(t+1) = \max\!\bigl(W_{\min},\; W_{\text{sim}}(t) + a P_t - b\,\text{PET}_t - c W_{\text{sim}}(t) + k\bigr), \quad a,b \ge 0,\; c \in [0,1].$$
   - The vertical hydro-mechanical slope $g_y$ ($\text{mm}\,\text{cm}^{-1}$) is estimated through the origin on safe 6-day training increments, and the stationary Ornstein–Uhlenbeck (OU) residual parameters $(\tau_y, \sigma_{r,y})$ are profiled across valid training segments:
     $$m(t) = g_y W(t), \qquad C_r(t_i, t_j) = \sigma_{r,y}^2 \exp\!\left(-\frac{|t_j - t_i|}{\tau_y}\right).$$
   - For the no-hydrology ablation (`g = 0`), `fit_zero_hydro_ou` profiles $(\tau_{0,y}, \sigma_{r0,y})$ directly on demeaned training laser segments.

3. **Precision-Matrix Temporal Point Smoother (`src/insar_wetlands/temporal_fusion_x150.py`)**
   - Given acquisition nodes $t_0 < \dots < t_{N-1}$ with sparse OU precision $Q = C_r^{-1}$, incidence matrix $D \in \{-1, 0, +1\}^{M \times N}$ mapping pairs $k = (i_k, j_k)$ to node differences, and diagonal observation precision $W = \text{diag}(1 / \sigma_{\text{vert},k}^2)$, the posterior residual mean $\hat{r}$ and covariance $\Sigma$ solve:
     $$P = Q + D^\top W D, \qquad P \hat{r} = D^\top W \bigl(y_{\text{vert}} - D m\bigr), \qquad \Sigma = P^{-1}.$$
   - Posterior node levels are $\hat{h} = m + \hat{r}$, posterior pair increments are $\Delta \hat{h}_k = \hat{h}_{j_k} - \hat{h}_{i_k}$, and exact posterior increment variances are $\text{Var}(\Delta \hat{h}_k) = \Sigma_{j_k j_k} + \Sigma_{i_k i_k} - 2\Sigma_{i_k j_k}$.
   - Base vertical noise $\sigma_{\text{base},k} = \sigma_{\text{LOS},y}(\Delta t_k, \text{state}_k) / u_{\text{LOS},k}$ is calibrated on stable-ground Cramer–Rao residuals outside year $y$; detectability weighting sets $\sigma_{\text{vert},k} = \sigma_{\text{base},k} / \max(p_{\text{detect},y,k}, 0.05)$ using a fold-local logistic classifier (`fit_detectability_model`).

4. **Transect Hydrological Association (`src/insar_wetlands/transect_response.py`, `experiments/transect_response_x148.py`)**
   - Tests whether referenced vertical radar increments vary with local water-table change $\Delta\text{WTD}_{u,k}$ and standardised static distance into the mat $z_u = (d_u - \bar{d}) / \sigma_d$ across the 8 radar units $u \in \{\text{P1},\dots,\text{P7},\text{P8+P9}\}$:
     $$y_{u,k} = \alpha_u + \bigl(b_0 + b_{\text{depth}} z_u\bigr)\Delta\text{WTD}_{u,k} + \varepsilon_{u,k}.$$
   - Inference uses 2,000 joint calendar-block bootstrap draws (`joint_bootstrap`) resampled simultaneously across tracks and units (the synthetic demo uses a bounded edge coordinate $1 - \exp(-d_u / 65\text{ m})$).

5. **Withheld-Block Spatial Raft versus Edge-Taper Ablation (`src/insar_wetlands/spatial_raft.py`, `src/insar_wetlands/spatial_scores.py`, `experiments/spatial_edge_ablation_x149.py`)**
   - For each 5×5-cell target block $b$ and held-out year $y$, training mat cells exclude block $b$ plus a Chebyshev buffer ($1$ cell primary, $2$ cells sensitivity):
     $$\Delta \hat{h}_{k,c}^{\text{uniform}} = \Delta \hat{c}_{-b}(k), \qquad \Delta \hat{h}_{k,c}^{\text{edge}} = \Delta \hat{c}_{-b}(k)\bigl[1 + b_{-b,-y}(z_c - z_{\text{ref},-b})\bigr],$$
     where $\Delta \hat{c}_{-b}(k)$ is the OU-smoothed out-of-block mat median increment, $z_c$ is the standardised distance-into-mat coordinate over the mat mask ($z_{\text{ref},-b}$ is its out-of-block training median), and $b_{-b,-y}$ is fitted on out-of-block, out-of-year training pairs.

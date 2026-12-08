import type { ProjectConfig } from '@/types/project';

export const PROJECT: ProjectConfig = {
  slug: 'SAr-adapted',
  name: 'SAr-adapted',
  badgeText: 'Research Code · CI Verified',
  domainKicker: 'SENTINEL-1 C-BAND INSAR · FLOATING PEATLAND HYDROLOGY',
  headline: 'Evaluating Sentinel-1 C-band InSAR skill and seasonal limits on a floating peatland.',
  summary:
    'Reproducible Python research package and xarray/NetCDF analytical pipeline measuring how reliably Sentinel-1 interferometry tracks vertical peat-mat motion ("mire breathing") against ground-truth hydrological piezometers at Rzecin, western Poland.',
  problemStatement:
    'Floating peatlands oscillate vertically with groundwater recharge and drawdown, but winter snow/ice accumulation and vegetation phenology degrade C-band interferometric coherence. Separating genuine short-term radar skill from multi-season unwrapping drift requires strict alignment and transparent diagnostic scoring.',
  solutionOverview:
    'Combines Sentinel-1 InSAR time series (ASF HyP3, MintPy, OPERA COMPASS), ERA5 meteorological forcings, and hydrological evaluation routines into a YAML-configured xarray/NetCDF package with state-space modelling, deterministic synthetic demos (`make demo`), Ruff linting, and automated pytest CI.',
  repoUrl: 'https://github.com/AimenSayoud/SAr-adapted',
  ciBadgeUrl: 'https://github.com/AimenSayoud/SAr-adapted/actions/workflows/ci.yml/badge.svg',
  ciRunUrl: 'https://github.com/AimenSayoud/SAr-adapted/actions',
  licenseLabel: 'Open Research Code (see LICENSE & CITATION.cff)',
  hasCitation: true,
  heroMedia: {
    src: '/screenshots/synthetic-scoring.png',
    alt: 'SAR-adapted peatland hydrological modeling & synthetic scoring benchmark',
    caption: 'Sentinel-1 SAR & Sentinel-2 multi-sensor peatland modeling pipeline',
    meta: 'Rzecin Peatland · EO Research',
  },
  theme: {
    accentLight: '#0c6e63',
    accentDark: '#38bfa8',
    accentSoftLight: '#e2f1ee',
    accentSoftDark: '#13312d',
    accentInkLight: '#ffffff',
    accentInkDark: '#061c19',
    signalLight: '#b85d19',
    signalDark: '#eb9350',
  },
  metrics: [
    { label: 'Study Ecosystem', value: 'Rzecin Fen', note: 'Floating peatland, western Poland' },
    { label: 'Radar Stack', value: 'Sentinel-1 C-Band', note: 'ASF HyP3 · MintPy · COMPASS' },
    { label: 'Data Cube', value: 'xarray / NetCDF', note: 'CF-style alignment + ERA5' },
    { label: 'Verification', value: 'make check CI', note: 'Synthetic tests + Ruff lint' },
  ],
  pipelineCaption:
    'Deterministic scientific workflow separating radar cube ingestion, seasonal alignment, state-space reconstruction, and synthetic test verification.',
  pipelineStages: [
    { step: '01', title: 'Radar & Met', subtitle: 'S1 + ERA5', detail: 'HyP3 / MintPy stacks' },
    { step: '02', title: 'Cube Build', subtitle: 'xarray / NetCDF', detail: 'CRS & epoch alignment', accent: true },
    { step: '03', title: 'State-Space', subtitle: 'Reconstruction', detail: 'Increment & level skill' },
    { step: '04', title: 'Diagnostics', subtitle: 'Protocol YAML', detail: 'Synthetic CI gates' },
  ],
  modules: [
    { path: 'examples/synthetic_scoring.py', role: 'Public deterministic demo comparing truth vs scaled radar estimates without field data', stack: 'Python · NumPy' },
    { path: 'examples/synthetic_temporal_spatial.py', role: 'Combined temporal-spatial recovery walkthrough on synthetic inputs', stack: 'Python · SciPy' },
    { path: 'config/protocol.yaml', role: 'Declarative evaluation protocol, seasonal thresholds, and experiment configuration', stack: 'YAML' },
    { path: 'docs/ARCHITECTURE.md', role: 'Library layout, reconstruction equations, and processing layers', stack: 'Markdown' },
    { path: 'docs/REPRODUCIBILITY.md', role: 'Clear boundary between public synthetic runs and held-separately field observations', stack: 'Reproducible Science' },
  ],
  decisions: [
    {
      title: 'Explicit separation of public code and field observations',
      rationale:
        'Field piezometer logs and the working manuscript are held separately while the entire analysis library, evaluation protocol, and synthetic scoring examples run cleanly on any machine via `make demo && make test`.',
    },
    {
      title: 'Evaluating both increment skill and cumulative level drift',
      rationale:
        'A scaled or biased radar estimate can correlate strongly in shape while still accumulating large seasonal level errors. Scoring slope, increment error, and cumulative drift explicitly prevents misleading correlation claims.',
    },
    {
      title: 'Self-describing xarray/NetCDF analytical cubes',
      rationale:
        'Encapsulating satellite displacement, coherence masks, and ERA5 covariates inside labelled NetCDF coordinates eliminates silent resampling and date-alignment bugs.',
    },
    {
      title: 'Citable research software engineering',
      rationale:
        'Includes `CITATION.cff`, declarative `protocol.yaml`, Ruff static analysis, and automated GitHub Actions CI so every methodological revision remains traceable.',
    },
  ],
  stack: ['Python', 'R', 'xarray', 'NetCDF', 'Sentinel-1 InSAR', 'ASF HyP3', 'MintPy', 'OPERA COMPASS', 'ERA5', 'NumPy', 'SciPy', 'pytest', 'Ruff'],
  quickstartCommands: [
    'git clone https://github.com/AimenSayoud/SAr-adapted.git',
    'cd SAr-adapted && python -m venv .venv && source .venv/bin/activate',
    'python -m pip install -e ".[dev]"',
    'make demo && make test && make lint',
  ],
  screenshots: [
    {
      src: '/screenshots/study-overview.svg',
      title: 'Conceptual Study & Alignment Overview',
      caption: 'Sentinel-1 radar observations over a floating peat mat aligned with ground-truth hydrological evaluation workflow (from docs/assets/study-overview.svg).',
    },
    {
      src: '/screenshots/synthetic-scoring.png',
      title: 'Deterministic Synthetic Scoring Example',
      caption: 'Output of `make demo`: illustrates why a half-sized estimate matches temporal shape while showing slope 0.5 and nonzero increment error (synthetic example, not measured Rzecin field data).',
    },
  ],
  labTitle: 'Synthetic InSAR Scoring & Seasonal Regime Explorer',
  labSubtitle: 'Interactive counterpart to `make demo`: adjust estimate scaling and inspect seasonal C-band regimes.',
};

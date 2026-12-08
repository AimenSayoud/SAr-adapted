'use client';

import { useMemo, useState } from 'react';

const SEASONS = [
  {
    id: 'spring',
    label: 'Spring Thaw',
    coherence: 'Recovering (Moderate)',
    mechanism: 'Post-melt surface saturation transitions toward active growing-season peat mat rebound.',
    caveat: 'Residual surface ponding and rapid thaw pulses can introduce short-baseline phase noise.',
  },
  {
    id: 'summer',
    label: 'Summer Mire Breathing',
    coherence: 'Short-Baseline Skill Window',
    mechanism: 'Evapotranspiration and rain pulses drive vertical oscillation of the floating peat mat tracked by short-baseline C-band pairs.',
    caveat: 'Dense fen vegetation growth progressively attenuates C-band backscatter over long temporal baselines.',
  },
  {
    id: 'autumn',
    label: 'Autumn Recharge',
    coherence: 'Moderate to High',
    mechanism: 'Senescence reduces canopy volume scattering while rainfall recharges water table levels.',
    caveat: 'Rapid moisture jumps between 6/12-day passes require careful temporal unwrapping checks.',
  },
  {
    id: 'winter',
    label: 'Winter Snow / Ice',
    coherence: 'Decorrelation Limit',
    mechanism: 'Wet snow, freeze-thaw crusts, and ice cover break interferometric phase continuity across the floating fen.',
    caveat: 'Accumulated phase errors across winter gaps limit unassisted multi-year cumulative level tracking.',
  },
] as const;

// Deterministic synthetic truth series (20 epochs) mirroring make demo's pedagogical illustration
const TRUTH = [0, 0.4, 1.1, 1.8, 2.2, 1.9, 1.2, 0.5, -0.3, -1.1, -1.7, -1.9, -1.4, -0.6, 0.2, 0.9, 1.5, 1.7, 1.1, 0.3];

export function InteractiveLab() {
  const [scale, setScale] = useState(0.5);
  const [seasonId, setSeasonId] = useState<(typeof SEASONS)[number]['id']>('summer');

  const season = SEASONS.find((s) => s.id === seasonId) ?? SEASONS[1];

  const stats = useMemo(() => {
    const est = TRUTH.map((v) => v * scale);
    const diffs = TRUTH.slice(1).map((v, i) => v - TRUTH[i]);
    const estDiffs = est.slice(1).map((v, i) => v - est[i]);
    const sqErr = diffs.map((d, i) => (estDiffs[i] - d) ** 2);
    const incRmse = Math.sqrt(sqErr.reduce((a, b) => a + b, 0) / sqErr.length);
    const maxAbsLevelErr = Math.max(...TRUTH.map((v, i) => Math.abs(est[i] - v)));
    return { est, incRmse, maxAbsLevelErr };
  }, [scale]);

  const toPath = (series: number[]) =>
    series
      .map((val, idx) => {
        const x = 28 + (idx / (series.length - 1)) * 424;
        const y = 96 - val * 28;
        return `${idx === 0 ? 'M' : 'L'} ${x.toFixed(1)} ${y.toFixed(1)}`;
      })
      .join(' ');

  return (
    <div className="lab-card">
      <div className="lab-tabs" role="group" aria-label="Seasonal C-band InSAR regimes">
        {SEASONS.map((s) => (
          <button
            key={s.id}
            type="button"
            className={`lab-tab ${seasonId === s.id ? 'active' : ''}`}
            onClick={() => setSeasonId(s.id)}
          >
            {s.label}
          </button>
        ))}
      </div>

      <div className="lab-grid">
        <div className="lab-panel">
          <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', marginBottom: '0.6rem', gap: '0.75rem', flexWrap: 'wrap' }}>
            <label htmlFor="scale-slider" style={{ fontFamily: 'var(--font-mono)', fontSize: '0.76rem', color: 'var(--ink-muted)' }}>
              SYNTHETIC ESTIMATE SCALE FACTOR: <strong style={{ color: 'var(--accent)' }}>{scale.toFixed(2)}×</strong>
            </label>
            <button type="button" className="lab-tab" onClick={() => setScale(0.5)} style={{ padding: '0.24rem 0.6rem', fontSize: '0.74rem' }}>
              Reset to make demo (0.50×)
            </button>
          </div>
          <input
            id="scale-slider"
            type="range"
            min={0.25}
            max={1.25}
            step={0.05}
            value={scale}
            onChange={(e) => setScale(Number.parseFloat(e.target.value))}
            style={{ width: '100%', marginBottom: '0.8rem' }}
          />

          <svg viewBox="0 0 480 185" style={{ width: '100%', height: 'auto', display: 'block' }} role="img" aria-label="Synthetic truth versus scaled radar estimate series">
            <line x1="28" y1="96" x2="452" y2="96" stroke="var(--border-strong)" strokeDasharray="4 4" />
            <path d={toPath(TRUTH)} fill="none" stroke="var(--ink)" strokeWidth="2.2" />
            <path d={toPath(stats.est)} fill="none" stroke="var(--accent)" strokeWidth="2.2" strokeDasharray="6 3" />
            <text x="28" y="20" className="svg-kicker">SYNTHETIC ILLUSTRATION (NOT MEASURED RZECIN DATA)</text>
            <text x="28" y="172" className="svg-sub">Solid: synthetic truth · Dashed: {scale.toFixed(2)}× estimate</text>
          </svg>

          <div className="lab-kv-grid">
            <div className="lab-kv">
              <span>Pearson r</span>
              <strong>1.000</strong>
            </div>
            <div className="lab-kv">
              <span>Regression Slope</span>
              <strong>{scale.toFixed(2)}</strong>
            </div>
            <div className="lab-kv">
              <span>Increment RMSE</span>
              <strong>{stats.incRmse.toFixed(3)}</strong>
            </div>
            <div className="lab-kv">
              <span>Max Level Error</span>
              <strong>{stats.maxAbsLevelErr.toFixed(2)}</strong>
            </div>
          </div>
        </div>

        <div className="lab-panel">
          <p className="eyebrow" style={{ marginBottom: '0.35rem' }}>
            SEASONAL REGIME // {season.label.toUpperCase()}
          </p>
          <h3 className="panel-heading" style={{ marginBottom: '0.5rem' }}>
            {season.coherence}
          </h3>
          <p className="body-prose" style={{ marginBottom: '0.85rem' }}>
            {season.mechanism}
          </p>
          <div style={{ padding: '0.75rem 0.9rem', borderRadius: '6px', background: 'var(--surface)', border: '1px solid var(--border)' }}>
            <span style={{ display: 'block', fontFamily: 'var(--font-mono)', fontSize: '0.7rem', color: 'var(--signal)', fontWeight: 600, marginBottom: '0.25rem' }}>
              DIAGNOSTIC CONSTRAINT
            </span>
            <p className="body-prose" style={{ fontSize: '0.86rem' }}>
              {season.caveat}
            </p>
          </div>
          <p className="muted-copy" style={{ fontSize: '0.8rem', marginTop: '0.9rem' }}>
            Notice on the left: even when <strong>r = 1.000</strong>, a 0.50× estimate still exhibits large increment and level errors — the exact pitfall `SAr-adapted` guards against in `config/protocol.yaml`.
          </p>
        </div>
      </div>
    </div>
  );
}

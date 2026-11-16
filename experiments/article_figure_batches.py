"""Publication redraws from frozen tables only; no fitting or resampling."""
from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
PLAN = ROOT / '08_deliverables/article_plan'
SOURCE = ROOT / '08_deliverables/publication_tests/X-148/run01'
OUT = PLAN / 'figures/revision_2026-11-09'
TRACKS = [('ascending', '#0072B2', 'o'), ('descending', '#D55E00', '^')]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def export(fig, name):
    for suffix in ('pdf', 'svg', 'png'):
        fig.savefig(OUT / f'{name}.{suffix}', dpi=600, facecolor='white')
    plt.close(fig)


def primary(frame):
    return frame.loc[(frame.period_test == 'primary_2021') &
                     (frame['case'] == 'primary') & (frame.block_days == 28)].copy()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [SOURCE / 'unit_coefficients.csv', SOURCE / 'summary.csv',
             PLAN / 'tables/f6_span_exceedance.csv']
    before = {str(p.relative_to(ROOT)): sha(p) for p in paths}
    units, summary = primary(pd.read_csv(paths[0])), primary(pd.read_csv(paths[1]))
    assert len(units) == 16 and len(summary) == 2
    assert not units.duplicated(['track', 'unit']).any()
    assert (units.ci_low <= units.slope_mm_per_cm).all()
    assert (units.ci_high >= units.slope_mm_per_cm).all()
    units.to_csv(OUT / 'transect_plotted_units.csv', index=False)
    summary.to_csv(OUT / 'transect_plotted_primary.csv', index=False)
    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 8,
                         'axes.titlesize': 9, 'axes.labelsize': 8,
                         'pdf.fonttype': 42, 'ps.fonttype': 42,
                         'svg.fonttype': 'none', 'axes.spines.top': False,
                         'axes.spines.right': False}):
        fig = plt.figure(figsize=(190/25.4, 140/25.4), layout='constrained')
        gs = fig.add_gridspec(2, 2, height_ratios=[1.7, 1])
        axs = [fig.add_subplot(gs[0, i]) for i in range(2)]
        for ax, (track, color, marker) in zip(axs, TRACKS):
            d = units[units.track == track].sort_values('depth_into_mat_m')
            x, y = d.depth_into_mat_m, d.slope_mm_per_cm
            ax.errorbar(x, y, yerr=[y-d.ci_low, d.ci_high-y], fmt=marker,
                        color=color, capsize=2, markersize=4, linewidth=1)
            ax.axhline(0, color='0.45', lw=.7)
            ax.set(xlim=(25, 260), ylim=(-2.5, 4.7), xlabel='Distance into mat (m)',
                   title=f'({"a" if track == "ascending" else "b"}) {track.capitalize()}')
            for j, row in enumerate(d.itertuples()):
                ax.annotate(row.unit, (row.depth_into_mat_m, row.ci_high),
                            xytext=(0, 22 if row.unit == 'P7' else 6), textcoords='offset points',
                            ha='center', fontsize=6.5)
            ax.grid(axis='y', color='0.92', linewidth=.5)
        axs[0].set_ylabel('Radar response to local WTD change\n(vertical mm per cm)')
        axs[1].set_yticklabels([])
        ax = fig.add_subplot(gs[1, :])
        for y, (track, color, marker) in zip([1, 0], TRACKS):
            r = summary[summary.track == track].iloc[0]
            ax.errorbar(r.b_depth, y, xerr=[[r.b_depth-r.ci_low], [r.ci_high-r.b_depth]],
                        fmt=marker, color=color, capsize=3, markersize=5)
            ax.text(1.01, y, f'{r.b_depth:.3f} [{r.ci_low:.3f}, {r.ci_high:.3f}]',
                    va='center', fontsize=7)
        ax.axvline(0, color='0.4', lw=.8)
        ax.set(xlim=(-.12, 1.55), ylim=(-.6, 1.6), yticks=[1, 0],
               yticklabels=['Ascending', 'Descending'],
               xlabel='Response gradient (vertical mm per cm WTD per SD of distance)',
               title='(c) Primary gradient: 28-day blocks; 95% bootstrap intervals')
        ax.set_xticks([0, .25, .5, .75, 1])
        fig.suptitle('Observed transect response, 2021', fontsize=11)
        fig.supxlabel('28 ascending / 27 descending pairs; 7 occupied blocks per track; P8/P9 share one radar cell', fontsize=7)
        export(fig, 'transect_response')

        # Descriptive risk, preserving source bins and counts, without invalid independence intervals.
        risk = pd.read_csv(paths[2])
        assert np.allclose(risk.share, risk.beyond / risk.pairs)
        risk.to_csv(OUT / 'ambiguity_plotted_data.csv', index=False)
        fig, axs = plt.subplots(2, 1, figsize=(160/25.4, 130/25.4),
                                sharex=True, layout='constrained', height_ratios=[2, 1])
        for track, color, marker in TRACKS:
            d = risk[risk.track == track].sort_values('lag_median_days')
            axs[0].plot(d.lag_median_days, d.share*100, marker=marker,
                        color=color, linestyle='-' if track == 'ascending' else '--', label=track.capitalize())
            axs[1].plot(d.lag_median_days, d.pairs, marker=marker, color=color,
                        linestyle='-' if track == 'ascending' else '--')
        axs[0].set(ylim=(-2, 103), ylabel='Pairs beyond principal-phase interval (%)',
                   title='(a) Ground-record diagnostic of phase-ambiguity risk')
        axs[0].legend(frameon=False)
        axs[1].set(ylabel='Pair count', xlabel='Pair length (days; logarithmic scale)',
                   title='(b) Available pairs in each source bin')
        axs[1].set_xscale('log')
        axs[1].set_xticks([6, 12, 24, 48, 96, 180, 365, 730], ['6','12','24','48','96','180','365','730'])
        for ax in axs:
            ax.grid(axis='y', color='0.9', lw=.5)
        fig.supxlabel('Descriptive proportions; overlapping pairs are dependent. No confidence interval is asserted.', fontsize=7)
        export(fig, 'ambiguity_risk_descriptive')
    assert before == {str(p.relative_to(ROOT)): sha(p) for p in paths}
    outputs = {p.name: sha(p) for p in OUT.iterdir() if p.suffix in {'.png','.pdf','.svg','.csv'}}
    (OUT / 'manifest.json').write_text(json.dumps({
        'inputs_sha256': before, 'script_sha256': sha(Path(__file__)),
        'python': platform.python_version(), 'matplotlib': matplotlib.__version__,
        'pandas': pd.__version__, 'outputs_sha256': outputs,
        'transformations': ['Select registered 2021 primary and 28-day rows',
                            'Plot existing coefficients and intervals without refitting',
                            'Multiply source proportions by 100; retain source lag bins',
                            'Omit independence-based Wilson intervals; no replacement CI fitted'],
        'validation': {'unit_rows': len(units), 'primary_rows': len(summary),
                       'source_bytes_unchanged': True},
        'publisher_status': 'Provisional RSE working figures; exact journal guidance access failed'
    }, indent=2) + '\n')


if __name__ == '__main__':
    main()

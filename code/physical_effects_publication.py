"""Redraw the frozen physical-effect audit at its final publication width.

Only reads effects_2026-11-01.json and writes the new PDF/PNG pair. The frozen
physical_effects_figures.py entry point and its PDF/PNG/CSV remain untouched.
"""
from pathlib import Path
import json
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# The isolated archive provides a local copy of the repository style.
ROOT = Path(__file__).resolve().parents[1]
tools = ROOT/'tools' if (ROOT/'tools/figure_style.py').is_file() else ROOT.parent.parent/'tools'
sys.path.insert(0, str(tools))
from figure_style import apply_style, save_figure, panel_label, BLUE, RED, GREEN



def main():
    apply_style(font_size=8.5)
    data = json.loads((ROOT/'data/physical_effects/effects_2026-11-01.json').read_text())
    times = np.asarray(data['times'])
    scan32 = next(s for s in data['scans'] if s['N'] == 32)
    scan48 = next(s for s in data['scans'] if s['N'] == 48)
    center32 = next(r for r in scan32['records'] if r['offset'] == 0.)
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 5.15), layout='constrained')

    ax = axes[0, 0]
    series = [('Full PI', 'full', BLUE, '-'),
              ('Independent atoms', 'noninteracting', RED, '--'),
              ('Phase-ensemble MF', 'meanfield_phase_ensemble', GREEN, ':')]
    for label, key, color, style in series:
        ax.plot(times, np.asarray(center32[key])[:, 0],
                color=color, linestyle=style, label=label)
    ax.set(xlim=(0, 6), ylim=(-.18, .20), xlabel=r'$\gamma t$', ylabel=r'$\delta n(t)$')
    ax.set_title(r'Coherence response ($N=32$)', loc='left')
    ax.legend(loc='lower right')
    ax.text(.98, .95, 'Same populations;\ndifferent coherences', ha='right', va='top',
            transform=ax.transAxes, fontsize=7.5)

    ax = axes[0, 1]
    control = data['fixed_detuning_control']
    sizes = [r['N'] for r in control['records']]
    peaks = [r['peak'][0] for r in control['records']]
    ax.plot(sizes, peaks, '-o', color=BLUE, markersize=3.8,
            markeredgecolor='white', markeredgewidth=.5,
            label='Interacting, fixed detuning')
    free_peak = float(np.max(abs(np.asarray(control['noninteracting'])[:, 0])))
    ax.axhline(free_peak, color=RED, linestyle='--', label='Independent atoms')
    # A line plot need not start at zero; retain every size and peak in the view.
    ax.set(xlim=(0, 51), ylim=(.10, .18), xlabel='$N$',
           ylabel=r'$\max_t |\delta n(t)|$', xticks=[0, 8, 16, 24, 32, 40, 48])
    ax.set_title('Fixed preparation and detuning', loc='left')
    ax.legend(loc='lower right')
    ax.annotate(f'{peaks[-1]:.4f}', (sizes[-1], peaks[-1]), xytext=(-3, -13),
                textcoords='offset points', ha='right', fontsize=7.5)
    ax.text(48, free_peak+.003, f'{free_peak:.4f}', ha='right', fontsize=7.5)

    ax = axes[1, 0]
    width = scan48['mixing_width']
    near = [r for r in scan48['records'] if abs(r['offset']) <= 4.01*width]
    x = np.array([r['offset']/width for r in near])
    residues = np.array([r['modes']['residues'] for r in near])[:, :, 1]
    ax.plot(x, residues[:, 0], '-o', color=BLUE, markersize=3.5,
            markeredgecolor='white', markeredgewidth=.5, label=r'$a_-$')
    ax.plot(x, residues[:, 1], '--s', color=RED, markersize=4.5,
            markerfacecolor='none', markeredgewidth=.85, label=r'$a_+$')
    ax.set(xlabel=r'$(\Delta-\Delta_*)/w_{48}$', ylabel='Signed density residue',
           xticks=[-4, -2, 0, 2, 4])
    ax.set_title(r'Residue exchange ($N=48$)', loc='left', pad=19)
    ax.legend(loc='center right')
    ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0), useMathText=True)

    ax = axes[1, 1]
    hi = min(scan48['records'], key=lambda r: abs(r['offset']-width))
    lo = min(scan48['records'], key=lambda r: abs(r['offset']+width))
    for label, key, color, style in [('Full PI', 'full', BLUE, '-'),
                                   ('Mean field', 'meanfield_phase_ensemble', GREEN, ':')]:
        difference = np.asarray(hi[key])[:, 1]-np.asarray(lo[key])[:, 1]
        ax.plot(times, difference, color=color, linestyle=style, label=label)
    ax.set(xlim=(0, 12), xlabel=r'$\gamma t$',
           ylabel=r'$s(\Delta_*+w)-s(\Delta_*-w)$')
    ax.set_title('Full-signal change', loc='left', pad=19)
    ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0), useMathText=True)
    ax.legend(loc='upper right')
    peak = np.max(abs(np.asarray(hi['full'])[:, 1]-np.asarray(lo['full'])[:, 1]))
    mantissa, exponent = f'{peak:.2e}'.split('e')
    ax.text(.98, .76, 'Peak $'+mantissa+rf'\times10^{{{int(exponent)}}}$',
            transform=ax.transAxes, ha='right', fontsize=7.5)

    for i, ax in enumerate(axes.flat):
        panel_label(ax, 'abcd'[i], x=-.18, y=1.03 if i < 2 else 1.10)
    save_figure(fig, ROOT/'figs/physical_effects_publication.pdf')
    plt.close(fig)


if __name__ == '__main__':
    main()

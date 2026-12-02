"""Plot the recorded seven-bin comparison of the pre-DR4 prescriptions."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

base = Path(__file__).resolve().parent
record = json.loads((base / 'july_curve.json').read_text())
run = record['comparisons'][0]
edges = np.array(record['edges'])
centres = np.sqrt(edges[:-1] * edges[1:])
fig, ax = plt.subplots(figsize=(7.4, 4.3), constrained_layout=True)
ax.axhline(0, color='#86909b', lw=0.8)
for name, label, color, line in [
    ('july_MG', 'July modified gravity', '#18598A', '-'),
    ('july_MI_half_dilution', 'July modified inertia, half-strength', '#AD532C', '-'),
    ('declared_1.137', 'Estimator template at 1.137', '#657163', '--'),
]:
    values = 100 * np.array(run['rows'][name]['predicted'])
    ax.stairs(values, edges, baseline=None, color=color, linestyle=line, lw=2, label=label)
ax.errorbar(centres, 100*np.array(run['observed']), yerr=100*np.array(run['errors']),
            fmt='o', ms=5, capsize=3, color='#20252A', label='Gaia DR4 pairs, statistical error', zorder=3)
ax.set_xscale('log')
ax.set_xticks([2,3,5,7,10,15,20,30], ['2','3','5','7','10','15','20','30'])
ax.tick_params(axis='x', which='minor', bottom=False)
ax.set_xlabel('Projected separation (thousand AU)')
ax.set_ylabel('Median velocity excess (%)')
ax.set_title('What the July prescriptions predict across separation', loc='left', fontsize=13, pad=10)
ax.set_ylim(-3,21); ax.grid(axis='y', lw=.55, color='#dadcde');ax.set_axisbelow(True)
ax.spines[['top','right']].set_visible(False)
handles, labels = ax.get_legend_handles_labels()
fig.legend(handles, labels, loc='outside lower center', frameon=False, ncol=2, fontsize=8.4)
fig.savefig(base/'july_curve.png', dpi=160)

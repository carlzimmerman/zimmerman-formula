"""CXC2 picture: the same two halos in the Bullet's scene, once as one clock and once as streams that cross. Reads cases/*.npz and *.json, computes nothing new.
usage: python3 -B cxc2_figure.py        writes cxc2_figure.png. Information only; adopts nothing."""
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
H = os.path.dirname(os.path.abspath(__file__)); INK, SOFT = '#191919', '#666666'; BLUE, ORANGE = '#257de0', '#f47230'
CM = LinearSegmentedColormap.from_list('one_hue', ['#ffffff', '#d6e6fa', '#9cc4f3', '#5a9ee9', '#257de0', '#1557a8', '#0b3266'])
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica Neue', 'Helvetica', 'Arial'], 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': SOFT, 'ytick.color': INK})
PAN = (('clock_n1_R0.5_b300_v2700_m0', 'One clock: the mass stays with the gas'), ('twin_n1_R0.5_b300_v2700_m0', 'Crossing streams: it goes with the galaxies'))
fig = plt.figure(figsize=(13.6, 5.2), dpi=150); fig.patch.set_facecolor('white')
ax = [fig.add_axes([0.015 + 0.33 * i, 0.10, 0.32, 0.72]) for i in range(2)]; ab = fig.add_axes([0.785, 0.17, 0.2, 0.56])
top = 0.0; Z = []
for name, _ in PAN:
    z = np.load(os.path.join(H, 'cases', name + '.npz')); o = json.load(open(os.path.join(H, 'cases', name + '.json'))); m = z['mass']; dx = float(z['dx']); k = np.fft.fftfreq(m.shape[0], dx) * 2 * np.pi, np.fft.fftfreq(m.shape[1], dx) * 2 * np.pi
    sm = lambda a, s: np.real(np.fft.ifft2(np.fft.fft2(a) * np.exp(-0.5 * s * s * (k[0][:, None] ** 2 + k[1][None, :] ** 2)))); Z.append((sm(m, 0.05) / 31.0, sm(z['xray'], 0.05), z['gal'], z['gas'], dx, o)); top = max(top, Z[-1][0].max())
for a, (name, title), (m, x, gal, gas, dx, o) in zip(ax, PAN, Z):
    e = [(-m.shape[0] / 2) * dx, (m.shape[0] / 2) * dx, (-m.shape[1] / 2) * dx, (m.shape[1] / 2) * dx]; c = 0.5 * (gal[0] + gal[1])
    im = a.imshow(m.T, origin='lower', extent=e, cmap=CM, vmin=0, vmax=top, interpolation='bilinear')
    X = (np.arange(m.shape[0]) + .5 - m.shape[0] / 2) * dx; Y = (np.arange(m.shape[1]) + .5 - m.shape[1] / 2) * dx
    a.contour(X, Y, x.T, levels=[x.max() * q for q in (0.12, 0.4, 0.75)], colors=ORANGE, linewidths=1.6)
    a.scatter(gal[:, 0], gal[:, 1], s=95, facecolor='white', edgecolor=INK, linewidth=1.8, zorder=5)
    a.set_xlim(c[0] - 0.78, c[0] + 0.78); a.set_ylim(c[1] - 0.56, c[1] + 0.56); a.set_xticks([]); a.set_yticks([]); [s.set_visible(False) for s in a.spines.values()]
    a.plot([c[0] - 0.70, c[0] - 0.20], [c[1] - 0.45] * 2, color=INK, lw=2); a.text(c[0] - 0.45, c[1] - 0.425, '500 kpc', ha='center', va='bottom', fontsize=10, color=INK); a.set_title(title, fontsize=12.5, loc='left', pad=8, color=INK, fontweight='bold')
fig.text(0.015, 0.045, 'One case of 54, not the kindest; computed, not observed.  White circles: central galaxies.  Orange: hot gas in X-rays.  Blue: all mass, as lensing would show it.  Measured: Clowe et al. 2006.', fontsize=10.5, color=SOFT)
fig.text(0.015, 0.93, 'Two halos in the scene of the Bullet Cluster: galaxies 721 kpc apart, moving apart at 2,700 km/s', fontsize=14, color=INK, fontweight='bold')
d = [[o['maps']['50']['k'][i] - o['maps']['50']['k'][i + 2] for i in range(2)] for *_, o in Z]; d = [[v / 31.0 for v in q] for q in d]
rows = [('Measured, big half', 0.31, 0.085, INK), ('Crossing streams', d[1][0], 0, BLUE), ('One clock', d[0][0], 0, BLUE), None, ('Measured, small half', 0.18, 0.078, INK), ('Crossing streams', d[1][1], 0, BLUE), ('One clock', d[0][1], 0, BLUE)]
ab.axvline(0, color='#b5b5b5', lw=1); y = 0; lab = []
for r in rows:
    if r: ab.errorbar(r[1], -y, xerr=r[2] or None, fmt='o', ms=9, color=r[3], capsize=0, lw=2, mec='white', mew=1.0); ab.text(r[1], -y + 0.30, '%+.2f' % r[1], ha='center', va='bottom', fontsize=9.5, color=INK); lab.append((-y, r[0]))
    y += 1
ab.set_yticks([q for q, _ in lab]); ab.set_yticklabels([t for _, t in lab], fontsize=10.5); ab.set_ylim(-6.7, 0.9); ab.set_xlim(-0.8, 0.8); ab.tick_params(axis='y', length=0); ab.tick_params(axis='x', labelsize=9.5)
[ab.spines[s].set_visible(False) for s in ('top', 'right', 'left')]; ab.spines['bottom'].set_color('#b5b5b5'); ab.set_title('Mass at galaxy minus mass at gas', fontsize=12.5, loc='left', pad=8, x=-0.42, color=INK, fontweight='bold'); ab.set_xlabel('in units of 3.1e9 Msun per square kpc', fontsize=9.5, color=SOFT)
fig.savefig(os.path.join(H, 'cxc2_figure.png'), facecolor='white'); print('written; differences clock %s, bodies %s' % (np.round(d[0], 2), np.round(d[1], 2)))

#!/usr/bin/env python3
"""SBP1 v1.2 figure: BOTH form B footings (canonical and alt, never pooled), the NFW fitted to DR3, and the LambdaCDM halo
predicted in advance (M200 1.17e12, Dutton-Maccio c200, Cautun+20 contraction; inputs SBP1_lcdm_inputs.json), with Ou+24's
Gaia DR3 points and SB1's rebuild. v1.0 / v1.1 showed only the canonical footing, the worse one for form B; that broke the
record's rule that both footings are always shown. Run from the repository root. kappa = 1/2 FITTED; not theory closed."""
import json, math, os
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open('campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json'))
INP = json.load(open(os.path.join(HERE, 'SBP1_lcdm_inputs.json')))
R2 = np.array(d['grids']['P2_R']); R5 = np.array(d['grids']['P5_R']); RR = np.r_[R2, R5]
G = 4.30091e-6; H0 = 67.7; RHO = 3 * (H0 / 1e3) ** 2 / (8 * math.pi * G)

def band(fo, m):
    src = d['predictions']['footing_independent']['NFW'] if m == 'NFW' else d['predictions'][fo][m]
    cs = [np.r_[src[k]['P2']['Vc'], src[k]['P5']['Vc']] for k in ('B1_s-', 'B1_s1', 'B1_s+')]
    return cs[1], np.minimum(cs[0], cs[2]), np.maximum(cs[0], cs[2])

def nfw_M(M200, c, r):
    r200 = (3 * M200 / (4 * math.pi * 200 * RHO)) ** (1 / 3); rs = r200 / c; m = math.log(1 + c) - c / (1 + c)
    x = np.asarray(r) / rs; return M200 * (np.log1p(x) - x / (1 + x)) / m

def predicted_contracted(M200, var='B1_s1'):
    N = d['predictions']['footing_independent']['NFW'][var]; f = N['NFW_fit']
    Mb = np.maximum.accumulate(np.maximum(R2 * (np.array(N['P2']['Vc']) ** 2 - G * nfw_M(f['M200'], f['c'], R2) / R2) / G, 0))
    Mbr = np.interp(RR, R2, Mb, right=Mb[-1])
    cm = INP['c_M']; c = 10 ** (cm['a'] + cm['b'] * math.log10(M200 * cm['h_pivot'] / cm['pivot_Msun_over_h']))
    p = INP['contraction']['cautun20']; Mt0 = nfw_M(M200, c, RR); Mdm0 = (1 - p['f_b_cosmic']) * Mt0; m = Mdm0.copy()
    for _ in range(200): m = 0.5 * m + 0.5 * p['A'] * (Mt0 / (m + Mbr)) ** p['B'] * Mdm0
    return np.sqrt(G * (Mbr + m) / RR)

ou = json.load(open('closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json'))['rows']
sb = json.load(open('closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr3.json'))
INK, INK2, SURF = '#0b0b0b', '#52514e', '#fcfcfb'; BLUE, ORANGE = '#2a78d6', '#eb6834'
fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=200); fig.patch.set_facecolor(SURF); ax.set_facecolor(SURF)
for fo, ls, lab in (('canonical', '-', 'Form B, canonical footing (sealed)'), ('alt', '--', 'Form B, alt footing (sealed)')):
    c0, lo, hi = band(fo, 'RMv'); ax.fill_between(RR, lo, hi, color=BLUE, alpha=0.10, lw=0); ax.plot(RR, c0, ls, color=BLUE, lw=2, label=lab)
c0, lo, hi = band('canonical', 'NFW'); ax.fill_between(RR, lo, hi, color=ORANGE, alpha=0.12, lw=0)
ax.plot(RR, c0, '-', color=ORANGE, lw=2, label='Dark-matter halo, fitted to DR3')
VP = predicted_contracted(1.17e12)
ax.plot(RR, VP, ':', color=ORANGE, lw=2.2, label='Dark-matter halo, predicted (1.17e12, contracted)')
ax.errorbar([r['R'] for r in ou], [r['vc'] for r in ou], yerr=[[r['sig_minus'] for r in ou], [r['sig_plus'] for r in ou]], fmt='o', ms=4, mfc=SURF, mec=INK2, ecolor=INK2, elinewidth=1, capsize=0, label='Gaia DR3, Ou et al. 2024')
R = np.array(sb['R']); v = np.array(sb['vc']); lo = np.array(sb['lo']); hi = np.array(sb['hi']); m = R <= 27.5
ax.errorbar(R[m] + 0.15, v[m], yerr=[v[m] - lo[m], hi[m] - v[m]], fmt='s', ms=3.5, color=INK, elinewidth=1, capsize=0, label='Gaia DR3, our rebuild (SB1)')
ax.axvspan(27.5, 61, color=INK2, alpha=0.05, lw=0); ax.text(44, 252, '30–60 kpc: no self-built test;\nonly published DR4 analyses', ha='center', va='top', fontsize=8, color=INK2)
ax.set_xlim(4, 61); ax.set_ylim(155, 255); ax.set_xlabel('Distance from the Galactic centre (kpc)', color=INK); ax.set_ylabel('Circular speed (km/s)', color=INK)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_color(INK2)
ax.tick_params(colors=INK2); ax.grid(axis='y', color='#e6e5e0', lw=0.6); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=7.5, loc='upper right', bbox_to_anchor=(1.0, 0.86)); fig.tight_layout()
fig.savefig(os.path.join(HERE, 'fig_curves_v1_2.png'), facecolor=SURF)
json.dump(dict(R=RR.tolist(), predicted_contracted_1p17e12=VP.tolist()), open(os.path.join(HERE, 'fig_curves_v1_2_predicted.json'), 'w'), indent=1)
print('V predicted at 8.2, 20, 60 kpc:', [round(float(np.interp(x, RR, VP)), 1) for x in (8.178, 20, 60)])

#!/usr/bin/env python3
"""SBP1 figure: form B's sealed curve (CFG553 RM-v, canonical, B1 baryon band) and the NFW fitted to DR3, with Ou+24's
Gaia DR3 Table 1 and SB1's DR3 rebuild. Run from the repository root. kappa = 1/2 FITTED; not theory closed."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
d=json.load(open('campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json'))
R2=np.array(d['grids']['P2_R']); R5=np.array(d['grids']['P5_R'])
def band(fo,m):
    src=d['predictions']['footing_independent']['NFW'] if m=='NFW' else d['predictions'][fo][m]
    cs=[np.array(src[k]['P2']['Vc']) for k in ('B1_s-','B1_s1','B1_s+')]; cs5=[np.array(src[k]['P5']['Vc']) for k in ('B1_s-','B1_s1','B1_s+')]
    return np.r_[R2,R5], np.r_[cs[1],cs5[1]], np.minimum(np.r_[cs[0],cs5[0]],np.r_[cs[2],cs5[2]]), np.maximum(np.r_[cs[0],cs5[0]],np.r_[cs[2],cs5[2]])
ou=json.load(open('closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json'))['rows']
sb=json.load(open('closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr3.json'))
INK,INK2,SURF='#0b0b0b','#52514e','#fcfcfb'; BLUE,ORANGE='#2a78d6','#eb6834'
fig,ax=plt.subplots(figsize=(7.2,4.4),dpi=200); fig.patch.set_facecolor(SURF); ax.set_facecolor(SURF)
for (m,fo,c,lab) in (('RMv','canonical',BLUE,'Form B (sealed, canonical)'),('NFW','canonical',ORANGE,'Dark-matter halo (NFW fitted to DR3)')):
    R,c0,lo,hi=band(fo,m); ax.fill_between(R,lo,hi,color=c,alpha=0.15,lw=0); ax.plot(R,c0,color=c,lw=2,label=lab)
ax.errorbar([r['R'] for r in ou],[r['vc'] for r in ou],yerr=[[r['sig_minus'] for r in ou],[r['sig_plus'] for r in ou]],fmt='o',ms=4,mfc=SURF,mec=INK2,ecolor=INK2,elinewidth=1,capsize=0,label='Gaia DR3, Ou et al. 2024')
R=np.array(sb['R']);v=np.array(sb['vc']);lo=np.array(sb['lo']);hi=np.array(sb['hi']);m=R<=27.5
ax.errorbar(R[m]+0.15,v[m],yerr=[v[m]-lo[m],hi[m]-v[m]],fmt='s',ms=3.5,color=INK,elinewidth=1,capsize=0,label='Gaia DR3, our rebuild (SB1)')
ax.axvspan(27.5,61,color=INK2,alpha=0.05,lw=0); ax.text(44,236,'30–60 kpc: no self-built test;\nonly published DR4 analyses',ha='center',va='top',fontsize=8,color=INK2)
ax.set_xlim(4,61); ax.set_ylim(155,250); ax.set_xlabel('Distance from the Galactic centre (kpc)',color=INK); ax.set_ylabel('Circular speed (km/s)',color=INK)
for s in ('top','right'): ax.spines[s].set_visible(False)
for s in ('left','bottom'): ax.spines[s].set_color(INK2)
ax.tick_params(colors=INK2); ax.grid(axis='y',color='#e6e5e0',lw=0.6); ax.set_axisbelow(True)
ax.legend(frameon=False,fontsize=8,loc='lower left'); fig.tight_layout()
fig.savefig('closure_2026_11_25/SBP1_seal_paper/fig_curves.png',facecolor=SURF)

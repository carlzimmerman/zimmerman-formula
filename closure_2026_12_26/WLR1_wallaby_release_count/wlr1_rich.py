"""WLR1: how many are gas-rich, two ways. No speed used.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','..')+os.sep; X=R+'_external_data'+os.sep; W=os.path.join(R,'..','_external_data','wallaby_dr2')+os.sep; C=X+'wlr1'+os.sep
import csv, math, json, re
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
z=np.load(X+'rgo1_rings.npz',allow_pickle=True); w=np.array([str(n).startswith('WALLABY') for n in z['name']]); ms,mg=z['ms'][w],z['mg'][w]
if np.nanmedian(ms)>100: ms,mg=np.log10(ms),np.log10(mg)
a=[(x,y) for x,y in zip(ms,mg)]; n0=len(a)
s=[r for r in csv.DictReader(open(R+'closure_2026_12_26/SMD1_the_lag_in_small_discs/smd1_discs.csv')) if r['set']=='W']; a+=[(float(r['log_ms']),float(r['log_mg'])) for r in s]
a=np.array(a); g=a[:,1]-a[:,0]; m=np.log10(10**a[:,0]+10**a[:,1])
print('pilot discs weighed by us: ring store %d + SMD1 %d = %d'%(n0,len(s),len(a))); print('  gas over stars log: 16/50/84 %s'%np.percentile(g,[16,50,84]).round(2),' spread %.2f'%g.std())
print('  gas heavier than stars %.2f ; more than 3 times %.2f ; below 5e9 %.2f ; below 1e9 %.2f ; gas-rich and below 5e9 %.2f'%((g>0).mean(),(g>.5).mean(),(m<math.log10(5e9)).mean(),(m<9).mean(),((g>0)&(m<math.log10(5e9))).mean()))
L=np.load(C+'sel.npz'); J=json.load(open(R+'closure_2026_12_22/APF1_apertif_fresh_outer_speeds/apf1_light.json')); print('star mass line',J['fr'])
d=fits.open(X+'wrb1/sga/SGA-2020.fits',memmap=True)[1].data; c=np.array([(x,y,p,q,f,t,v,di,b) for x,y,p,q,f,t,v,di,b in zip(d['RA'],d['DEC'],d['G_MAG_SB26'],d['R_MAG_SB26'],d['Z_MAG_SB26'],d['R_MAG_SB25'],d['Z_LEDA'],d['D26'],d['BA'])],float); sc=SkyCoord(c[:,0],c[:,1],unit='deg')
k=np.where((L['wide']|L['anyw'])&~L['pil']&(L['bg']>18))[0]; hc=SkyCoord(L['ra'][k],L['dec'][k],unit='deg'); i,j,sep,_=hc.search_around_sky(sc,3.5*u.arcmin) if False else (*sc.search_around_sky(hc,3.5*u.arcmin)[:2],None,None)
v=c[:,6]*299792.458; best={}
for p,q in zip(i,j):
    if c[q,3]>0 and c[q,2]>0 and (not v[q]>0 or abs(v[q]-L['v'][k[p]])<300) and (p not in best or c[q,3]<c[best[p],3]): best[p]=q
P=np.array(sorted(best)); Q=np.array([best[p] for p in P]); kk=k[P]
gr=c[Q,2]-c[Q,3]; fr=10**(.4*(22.5-c[Q,3])); D=1.; lms=np.log10(.5)+J['fr']['c0']+J['fr']['c1']*(np.clip(gr,0,1)-.6)+np.log10(fr); lmg=np.log10(1.33*2.356e5*L['s'][kk]); G=lmg-lms
hg=SkyCoord(L['ra'][kk],L['dec'][kk],unit='deg').galactic; vlg=L['v'][kk]+300*np.sin(hg.l.rad)*np.cos(hg.b.rad); Dm=np.maximum(vlg,150)/68.4; M=np.log10(10**lms+10**lmg)+2*np.log10(Dm); pr=L['pr'][kk]; wide=L['wide'][kk]; inn=L['inn'][kk]
print('HIPASS galaxies in public tiles off the Milky Way, new: %d ; light in the atlas for %d'%(len(k),len(P)))
for nm,m_ in (('inner',inn),('wide',wide)):
    p=pr[m_]; print('  %-5s with light %3d, expected usable %.0f: gas heavier than stars %.0f, more than 3 times %.0f, below 5e9 %.0f, gas-rich and below 5e9 %.0f, below 1e9 %.0f'%(nm,m_.sum(),p.sum(),p[G[m_]>0].sum(),p[G[m_]>.5].sum(),p[M[m_]<9.699].sum(),p[(G[m_]>0)&(M[m_]<9.699)].sum(),p[M[m_]<9].sum()))
print('  log gas over stars 16/50/84',np.percentile(G,[16,50,84]).round(2))
np.savez(C+'rich.npz',kk=kk,G=G,M=M,pr=pr,wide=wide,inn=inn)

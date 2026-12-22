#!/usr/bin/env python3
"""b_sparc.py -- reviewer B, PART 2.  Own row G10a: SPARC from the raw public tables, own halo recipe (Moster et al. 2013 stars-to-halo at z 0, numbers from memory; Dutton & Maccio 2014 concentration), no line shared with the record's grader.
Per galaxy one mass-to-light factor (disc 0.5, bulge 0.7, spread 0.1 dex prior); scatter = pooled rms of log10(g_obs/g_model), points weighted by 1/(e^2 + 0.03^2) in dex, speeds better than 10 per cent, inclination above 30, quality 1 or 2."""
import os, numpy as np, math
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../..')); D=os.path.join(R,'reviews/ugc08286_profile_2026_10_20/data')
G=4.30091e-6; KM=1e3; KPC=3.0857e19; A0={'canonical':9.3603e-11,'alt':1.1312e-10}
T={}
for l in open(os.path.join(D,'SPARC_Lelli2016c.mrt')).read().split('-'*80)[-1].splitlines():
    q=l.split()
    if len(q)>17:
        try: T[q[0]]=dict(inc=float(q[5]),L=float(q[7]),MHI=float(q[13]),Q=int(q[17]))
        except ValueError: pass
M={}
for l in open(os.path.join(D,'MassModels_Lelli2016c.mrt')).read().split('-'*80)[-1].splitlines():
    q=l.split()
    if len(q)>=8: M.setdefault(q[0],[]).append([float(x) for x in q[2:8]])
law=lambda b,a:0.5*b+np.sqrt(0.25*b*b+a*b)
Mh=np.logspace(9.5,15,400); x=Mh/10**11.590; Ms=Mh*2*0.0351/(x**-1.376+x**0.608); lgs=np.log10(Ms)
def halo(Mstar,r,s,fc=0.844):
    M200=10**np.interp(math.log10(Mstar),lgs,np.log10(Mh)); c=10**(0.905-0.101*math.log10(M200*0.7/1e12)); R2=(M200*G*2/(200*(0.07)**2))**(1/3); m=lambda x:np.log1p(x)-x/(1+x); return s*fc*M200*m(np.minimum(r/R2,1)*c)/m(c)
ups=np.logspace(-0.45,0.45,61)
def rms(foot,s,inner=None):
    a=A0[foot]; S=W=0.0; n=0; mean=0
    for g,d in M.items():
        t=T.get(g)
        if t is None or t['inc']<30 or t['Q']>2: continue
        d=np.array(d); r,v,e,vg,vd,vb=d.T; ok=(v>0)&(e/np.maximum(v,1e-9)<0.1)&(r>0)
        if ok.sum()<3: continue
        r,v,e,vg,vd,vb=[q[ok] for q in (r,v,e,vg,vd,vb)]; go=(v*KM)**2/(r*KPC); w=1/((2*e/v/math.log(10))**2+0.03**2); best=None
        for u in ups:
            gb=np.maximum((np.sign(vg)*vg**2+0.5*u*vd**2+0.7*u*vb**2)*KM**2/(r*KPC),1e-16); gm=law(gb,a)+(G*halo(max(0.5*u*t['L']*1e9,1e6),r,s)/r**2*KM**2/KPC if s>0 else 0); q=np.log10(go/gm); c=np.sum(w*q*q)+(math.log10(u)/0.1)**2
            if best is None or c<best[0]: best=(c,np.sum(w*q*q),np.sum(w),np.sum(w*q))
        S+=best[1]; W+=best[2]; mean+=best[3]; n+=1
    return math.sqrt(S/W),mean/W,n
for f in A0:
    print(f, ' | '.join(f'cold x {s}: rms {rms(f,s)[0]:.4f} dex, mean {rms(f,s)[1]:+.3f}' for s in (0,0.25,0.55,0.77,1.0)),'| galaxies',rms(f,0)[2])

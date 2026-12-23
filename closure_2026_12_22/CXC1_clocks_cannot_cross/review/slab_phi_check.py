"""Is the small f of the field rule real? Same slabs, other vacuum thresholds, plus one slab left alone, and the shape of the cold matter at the largest distance."""
import re, numpy as np
src=open('slab1d.py').read().split("if __name__")[0]
src=src.replace('np.where(rn<1e-6,0,vn)','np.where(rn<EPS,0,vn)').replace('return S,min(f)','k_=int(np.argmax([r[0] for r in res])); return S,min(f)').replace('res.append((sep,','PROF.append((sep,rho.copy(),v.copy()));res.append((sep,')
g={}; exec(src,g)
for rule in ('mom','phi'):
    for eps in (1e-6,1e-3,1e-2):
        g['EPS']=eps; g['PROF']=[]; o=g['run'](1.0,rule,1.4,N=600); s,r,v=max(g['PROF'],key=lambda a:a[0]); x=(np.arange(600)+.5)*16/600-8; dx=16/600
        m=r.sum()*dx; print(rule,'vacuum below',eps,'largest %.2f fmin %.2f med %.2f peaks %d'%o,'mass %.3f'%m,'density at x=0,.25,.5,.75,1,1.5:',[round(float(np.interp(q,x,r)),2) for q in (0,.25,.5,.75,1,1.5)],flush=True)
# one slab alone: put the second one at zero density
for rule in ('mom','phi'):
    for eps in (1e-6,1e-3,1e-2):
        a=src.replace('gal=np.array([-1.05,1.05])','v=v*0;gal=np.array([-1.05,1.05])').replace('while t<12:','while t<4:').replace('S=max(r[0] for r in res)','return rho').replace("sep>.3: ","False: ")
        a=a.replace('if res and sep<.3: break','pass'); q={'EPS':eps,'PROF':[]}; exec(a,q); r=q['run'](1.0,rule,1.0,N=600,ratio=0.0); print('alone',rule,'vacuum below',eps,'highest density after 4 crossing times %.3f, mass %.3f'%(r.max(),r.sum()*dx),flush=True)

# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# 1 how much of the gap real less sky sits in the fast pairs; 2 the recoil sums beyond 90 degrees and at right angles, from the lane's saved pairs
import numpy as np
S=_X + 'cir1/'
def st(fs,nm):
    v=[np.load(f)[nm] for f in fs]; T=np.vstack(v); return T[:,1],T[:,2],T[:,3]
R=np.load(_X + 'cir1/reader_realB.npy'); n=R[:,4]==1; real=(R[n,1],R[n,2],R[n,3])
def q(T):
    a,x,y=T; s=x*y>0; w=a<90; f=np.minimum(abs(x),abs(y))>=300; r=(a>=60)&(a<120)
    return dict(all=s[w].mean(),slow=s[w&~f].mean(),fast=s[w&f].mean(),part=(w&f).sum()/w.sum(),beyond=s[~w].mean(),right=s[r].mean(),n=w.sum())
r=q(real); print('real',{k:round(float(v),4) for k,v in r.items()})
sk={'UM':st([S+'sky_um_%d.npz'%a for a in range(3)],'B_main'),'TNG cores z.18':st([S+'core_%d.npz'%a for a in range(3)],'z 0.18|core|B'),'TNG cores z.27':st([S+'core_%d.npz'%a for a in range(3)],'z 0.27|core|B')}
for k,T in sk.items():
    s=q(T); gap=r['all']-s['all']
    # Shapley-like split: average of swapping the slow class first and last
    mix=lambda p,f,l: p*f+(1-p)*l
    slow=((mix(s['part'],s['fast'],r['slow'])-s['all'])+(r['all']-mix(r['part'],r['fast'],s['slow'])))/2
    print('%-15s'%k,{a:round(float(v),4) for a,v in s.items()},'gap %.4f, of it from slow pairs %.4f = %.0f per cent, from fast pairs %.0f per cent'%(gap,slow,100*slow/gap,100-100*slow/gap))
print()
E=dict(slow=(.0112,.008),fast=(.024,.017),beyond=(.0089,.006))
for w in ('um','tng'):
    o={}
    for nm in ("as simulated","stars and cold gas","with 3 times its stars in hot gas"):
        s=q(st([S+'recoil_%s_%d.npz'%(w,a) for a in range(3)],nm)); c={k:((r[k]-s[k])/np.hypot(*E[k]))**2 for k in E}; o[nm]=c
        print(w,'%-34s'%nm,{a:round(float(v),4) for a,v in s.items()},'chi2',{k:round(v,1) for k,v in c.items()},'slow+fast %.1f, with beyond 90 %.1f'%(c['slow']+c['fast'],sum(c.values())))
z=np.load(S+'bgs.npz'); d=z['desi']; m=z['m']; zz=z['z']
for nm,k in (('whole list',zz>-1),('z .01-.15',(zz>.01)&(zz<.15)),('z .01-.15, m>10.08',(zz>.01)&(zz<.15)&(m>10.08)),('z .01-.15, m>11',(zz>.01)&(zz<.15)&(m>11))): print('SDSS redshift, %s: %.3f'%(nm,1-d[k].mean()))

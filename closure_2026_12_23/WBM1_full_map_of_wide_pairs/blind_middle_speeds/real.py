import sys,warnings; warnings.filterwarnings('ignore'); from lib import *
smp,f=sys.argv[1:3]; a0=A0[f]; z=np.load(B+f'stars_{smp}.npz')
def P(**k): p=prep(z,**k); return cut(p,p['ok'])
def row(tag,p,u=None,**kw):
    r=default_rng(11); mod=model(p,a0,r,**kw); o=measure(p,a0,mod,r,u=u); show(f'{smp} {f} {tag}',o); return mod,o
p=P(); mod,o=row('MAIN',p); print('   N',o['n'],'\n   median u',np.round(o['med'],3),'\n   err     ',np.round(o['sg'],3),'\n   Newton  ',np.round(mod[3],3),'\n   ratio   ',np.round(o['med']/mod[3],3),flush=True)
# k and gamma both free over all bins
row('no speed cut in mocks',p,speedcut=False)
row('no speed/RV/distance cuts in mocks',p,speedcut=False,extracut=False)
row('flat e',p,ecc='flat'); row('e^1.3',p,ecc='e1.3')
row('dN/dlna flat (a^0)',p,slope=0.)
row('literal: no geometric terms in mocks',p,geom=False)
row('data corrected for geometry',p,u=p['uc'],corr=True)
row('errors x1.2',p,errscale=1.2)
q=P(offset=False); row('no parallax offset',q); row('no offset, no speed cut',q,speedcut=False)
row('own masses (a)',P(mass='a')); row('all pairs in M_G range (no MS cut)',P(ms=False))
row('lone M_G<10 stars only',cut(p,(p['MG1']<10)&(p['MG2']<10)))
row('sigma_u<0.1',cut(p,p['su']<.1))
hb=np.isfinite(p['drv']); row('both RVs',cut(p,hb))

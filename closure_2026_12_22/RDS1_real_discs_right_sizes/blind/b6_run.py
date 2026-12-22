"""w1 per unit extra pull for every disc, both footings; checks of the live halo; convergence."""
import time; from b3_bend import *
t=time.time(); g=Geo(nr=320); d=data(); Rd,M2,R2,rs,au=prep(d); o=dict(Rd=Rd,M2=M2,au=au); pc=lambda x:np.percentile(x,[16,50,84])
i=np.arange(5,3968,16)
for f,a0 in A0.items():
    r=solve(g,au/a0,M2,R2,rs,gauge='strict'); o[f+'_rigid'],o[f+'_live']=r['rigid']/au,r['live']/au; o['keep']=r['keep']*au*(1+1/M2)/2; o['Mc']=r['Mc']
    print(f,'w1 per 1e-12: rigid',pc(o[f+'_rigid']*1e-12),'live',pc(o[f+'_live']*1e-12),'live/rigid',pc(r['live']/r['rigid']),'pull balance',abs(r['bal']).max(),'finite',np.isfinite(r['live']).all(),'%.0fs'%(time.time()-t),flush=True)
np.savez(X+'bends.npz',**o)
def cmp(l,gg,ii=i,M=M2,**k):
    a=solve(g,(au/A0['canonical'])[ii],M2[ii],R2[ii],rs[ii],gauge='strict'); b=solve(gg,(au/A0['canonical'])[ii],M2[ii],R2[ii],rs[ii],gauge='strict')
    print(l,'rigid x',pc(b['rigid']/a['rigid']).round(4),'live x',pc(b['live']/a['live']).round(4),flush=True)
cmp('coarser mesh',Geo('t_m1n1.npz',nr=320)); cmp('finer rings',Geo('t_m2n2.npz',nr=320)); cmp('ratio 1.57',Geo(nr=320,ratio=1.57)); 
# a halo that only shifts by s: change of its potential = -s Phi0' cos; then rings relative to the halo obey the rigid equation
H=halo_tables(g,M2[i],R2[i],rs[i]); gh=H['Mn']/g.r**2; S=np.einsum('abk,dk->dab',g.T,gh); e=au[i]/A0['canonical']; KD=g.KN+g.spl(np.log(e))
r=solve(g,e,M2[i],R2[i],rs[i],gauge='strict',full=True); f=g.m*(1-1/(1+H['Mc']))[:,None]; s=.37*r['xr'].mean(1)
z=np.linalg.solve(KD+S,(f+np.einsum('ak,dk->da',g.C,gh)*s[:,None])[...,None])[...,0]
print('halo only shifted: w1 / rigid w1 - 1, worst',abs(z@g.w/(r['xr']@g.w)-1).max(),' heights = rigid + shift, worst',abs((z-s[:,None])/r['xr']-1).max())

"""Own live bends (canonical, table's halo) as a smooth function of errors in own mass, size, halo mass, r_s (units 0.2, 0.1, 0.2, 0.1 dex; halo mass follows own mass)."""
from b3_bend import *; import time; t=time.time(); g=Geo(); d=data(); n=len(d['Mb']); be=np.polyfit(np.log10(d['Mb']),3*d['lgV'],1)[0]; print('halo mass goes as own mass to',be)
def ex(u):
    q=dict(d); q['Mb']=d['Mb']*10**(.2*u[0]); q['th']=d['th']*10**(.1*u[1]); L=be*.2*u[0]+.2*u[2]; q['lgV']=d['lgV']+L/3; q['lgrs']=d['lgrs']+L/3+.1*u[3]
    Rd,M2,R2,rs,au=prep(q); r=solve(g,np.clip(au/A0['canonical'],1e-3,560),M2,R2,rs,gauge='strict'); return r['live']/au*d['ob']
rng=np.random.default_rng(8); lm=np.log10(d['Mb']); T=np.log10(np.maximum(d['th']*d['D'],1e-3)); dm=lm-lm.mean(); ds=T-np.polyval(np.polyfit(lm,T,1),lm); kM,kS=1-(.2/dm.std())**2,1-(.1/ds.std())**2
def S(): z=rng.normal(size=(4,n)); z[0]=-(1-kM)*dm/.2+kM**.5*z[0]; z[1]=-(1-kS)*ds/.1+kS**.5*z[1]; return z
U=[np.zeros((4,n))]+[rng.normal(size=(4,1))*np.ones((1,n))*1.7 for _ in range(34)]; V=[S() for _ in range(4)]; Y=[]
for k,u in enumerate(U+V): Y.append(ex(u)); print(k,'%.0fs'%(time.time()-t),flush=True)
np.savez(X+'r2_nodes.npz',U=np.array([u[:,0] for u in U]),V=np.array(V),Y=np.array(Y),dm=dm,ds=ds,kM=kM,kS=kS)

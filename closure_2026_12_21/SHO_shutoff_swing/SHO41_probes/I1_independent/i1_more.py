"""I1, after: distance scale with the footings; longer orbit from the larger distance; what the ripple step does to a smooth inner rise. python3 -I i1_more.py dir"""
import sys,warnings; sys.path.insert(0,sys.argv[1]); warnings.filterwarnings('ignore')
import i1_fit as F; from i1_compare import *
S=pickle.load(open('../cache/sample.pkl','rb')); q=[g['cmb']/g['D'] for g in S if g['D']>60 and g['how'].startswith('Cosmic')]; print('recession speed over distance beyond 60 Mpc, CosmicFlows-3: median %.1f, %d galaxies; median published distance error %.2f Mpc'%(np.median(q),len(q),np.median([g['De'] for g in S if g['how'].startswith('Cosmic')])))
s=Sam('locked','A'); n=np.log(s.nodes(P0)[:,1:]); m=n@SM.T; k=[1,2,4,6,9,14,19,29]; print('ripple factor 0.64: median change of the round speed, per cent, at',X[k],(100*np.median((.64-1)*(n-m),0))[k].round(2))
v=np.sqrt(X**2/(X**2+.5**2)); l=np.log(v); print('same on a perfectly smooth curve V = R/sqrt(R^2+0.5^2):',(100*(.64-1)*(l-SM@l))[k].round(2))
spL=SP.copy(); spL[6]=.1*L10
def go(a):
    nm,law,fx,sp,ts=a; s=Sam('locked',law); sc=np.array([np.sqrt(75/67.4) if how[data()[0]['n'][i]].startswith('Cosmic') else 1. for i in s.idx])[:,None]; F.H0=67.4/1000*(sc.max() if ts else 1); b=s.nodes; s.nodes=types.MethodType(lambda self,p,**k:b(p,**k)*sc,s); p,l,e,_=s.fit(h0,sp=sp,fixed=fx)
    return f"{nm:34s} {law} size {p[7]:+.3f} +- {e[7]:.3f} a0 {np.exp(p[0]):.3f} star scale {np.exp(p[6]):.2f} -2lnL {l:.1f}"
J=[('distances to 67.4, canonical',l,{0:np.log(.93603)},spL,0) for l in 'AB']+[('distances to 67.4, alt',l,{0:np.log(1.1312)},spL,0) for l in 'AB']+[('distances to 67.4, longer orbits','B',{},SP,1)]
if __name__=='__main__':
    for r in map(go,J): print(r,flush=True)

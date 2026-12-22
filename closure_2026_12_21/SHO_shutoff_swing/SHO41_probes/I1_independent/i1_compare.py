"""I1, AFTER reading the first run: add its choices to my code one at a time, to see what makes the difference. python3 -I i1_compare.py dir"""
import sys; sys.path.insert(0,sys.argv[1]); import types,csv
from multiprocessing import Pool
from i1_fit import *
h0=np.log([.015,.062,.067,.617,1.16]); XE=X
how={r['name']:r['distance_from'] for r in csv.DictReader(open('../SAMPLE.tsv'),delimiter='\t')}
def smooth(w=.6):
    A=np.zeros((60,60))
    for i in range(60):
        d=XE-XE[i]; g=np.exp(-.5*(d/w)**2); B=np.c_[np.ones(60),d]; A[i]=np.linalg.solve(B.T@(g[:,None]*B)+1e-9*np.eye(2),B.T*g)[0]
    return A
SM=smooth()
def one(a):
    name,law=a; o=name.split('+'); s=Sam('locked',law,incin=1. if 'outer' in o else 70.); base=s.nodes; q=[1.]
    if 'dist' in o: sc=np.array([np.sqrt(75/67.4) if how[data()[0]['n'][i]].startswith('Cosmic') else 1. for i in s.idx])[:,None]
    else: sc=np.ones((s.ng,1))
    def nodes(self,p,**k):
        n=base(p,**k)*sc
        if q[0]!=1.: l=np.log(n[:,1:]); m=l@SM.T; n=np.c_[n[:,0],np.exp(m+q[0]*(l-m))]
        return n
    s.nodes=types.MethodType(nodes,s)
    if 'top' in o:      # smooth parts as a share of the top speed, not of the local speed
        def cn(self,h):
            fl,ac,as_,le,fe=np.exp(h); l=np.log(np.maximum(s.u,1e-3)); k=np.exp(-np.abs(l[:,:,None]-l[:,None,:])/le); same=(s.sd[:,:,None]==s.sd[:,None,:]); t=s.vtop[:,None]/s.vr; C=(ac**2*k+as_**2*k*same)*(s.m[:,:,None]&s.m[:,None,:])*t[:,:,None]*t[:,None,:]
            i=np.arange(C.shape[1]); C[:,i,i]+=np.where(s.m,((fe*s.e)**2+(fl*s.vtop[:,None])**2)/s.vr**2,1.); return C
        s.cov_noise=types.MethodType(cn,s)
    if 'reach' in o:    # correlation in radius over the disc length, reach 2 lengths, 9 per cent; neighbour term 2.5 per cent
        def cn(self,h):
            d=np.abs(s.u[:,:,None]-s.u[:,None,:]); t=s.vtop[:,None]/s.vr; same=(s.sd[:,:,None]==s.sd[:,None,:]); C=(.09**2*np.exp(-d/2)+2*.025**2*.4**(d/.25)*same)*(s.m[:,:,None]&s.m[:,None,:])*t[:,:,None]*t[:,None,:]; i=np.arange(C.shape[1]); C[:,i,i]+=np.where(s.m,s.e**2/s.vr**2,1.); return C
        s.cov_noise=types.MethodType(cn,s)
    best=None
    for qq in ((.4,.6,.8,1.) if 'ripple' in o else (1.,)):
        q[0]=qq; p,l,e,_=s.fit(h0); l+=((qq-.8)/.3)**2 if 'ripple' in o else 0
        if best is None or l<best[1]: best=(p,l,e,qq)
    p,l,e,qq=best; print(f"{name:26s} {law} {s.ng} size {p[7]:+.3f} +- {e[7]:.3f} a0 {np.exp(p[0]):.3f} slope {p[1]:.2f} gas {10**p[2]:.2f} round {p[3]:.2f} heavy {1+p[4]:.2f} grad {p[5]:+.3f} ripple {qq} -2lnL {l:.1f}",flush=True)
if __name__=='__main__':
    N=['none','dist','ripple','top','reach','dist+ripple','dist+reach','dist+ripple+reach','dist+ripple+top']
    with Pool(6) as po: po.map(one,[(n,l) for n in N for l in 'AB'],chunksize=1)

"""Tests on known things, and exact counting of the free motions."""
from fieldeq import *
import sys,time
def show(tag,form,lam,kinds,ords,gauge="h",deg=None,Y0=0):
    t=time.time()
    act,M,res,_=build(Exact,form,lam,kinds,ords,gauge,Y0)
    bad=hermitian(Exact,act,M)
    n=2*(2+3*(len(kinds)+len(ords))+3+2*len(kinds)); deg=deg or n
    pol=charpoly(Exact,M,deg)
    nz=[i for i,c in enumerate(pol) if not c.zero()]
    print(f"{tag:58s} gauge {gauge:2s} size {len(act)} hermitian {'yes' if not bad else 'NO '+str([b[:3] for b in bad][:4])}  "
          f"degree in w: {nz[-1] if nz else None}  lowest power {nz[0] if nz else None}  odd powers {'none' if all(i%2==0 for i in nz) else 'YES'}  [{time.time()-t:.1f}s]",flush=True)
    return pol
if __name__=="__main__":
    lam=F(1,1000)
    show("vacuum","A",lam,[],[],"h")
    p=show("one dust, no push, rho=1/7","A",lam,[],[dict(rho=F(1,7))])
    show("one dust, no push, rho=1/7","A",lam,[],[dict(rho=F(1,7))],"xi")
    show("one dust, no push, lam=0","A",0,[],[dict(rho=F(1,7))])
    P=[c.r for c in p]
    while P[-1]==0: P.pop()
    mp.mp.dps=60
    lo=next(i for i,c in enumerate(P) if c!=0)
    q=[mp.mpf(P[i].numerator)/P[i].denominator for i in range(lo,len(P),2)][::-1]
    print("   w^2 of that dust:",[mp.nstr(x,20) for x in mp.polyroots(q,maxsteps=400,extraprec=400)],"  (expected 1,1 and -rho=-1/7 =",mp.nstr(-mp.mpf(1)/7,12),"in units 4piG=1, up to rho/k^2 terms)")

"""R2, R6: frequencies with the helper on patches i, ii, iii and the two-kind case; size of the helper; form B when momentum is held by hand."""
from t10_equations import *
from patches import *
from t10b_counts import n1,fre,kind
def roots10(var,form,lam,p,gauge="h",need=False):
    act,M=ripple(MP,var,form,lam,p["kinds"],p["ords"],gauge); nd=len(p["kinds"])+len(p["ords"])
    pol=charpoly(MP,M,2*(2+3*nd)+6); m=max(abs(x) for x in pol); pol=[x if abs(x)>m*mp.mpf(10)**-170 else mp.mpf(0) for x in pol]
    q=pol[0::2]; odd=max(abs(x) for x in pol[1::2])/m
    while q[-1]==0: q.pop()
    z=0
    while q[0]==0: q.pop(0); z+=1
    r=sorted(mp.polyroots(q[::-1],maxsteps=2000,extraprec=1200),key=abs)
    return (2*(len(q)-1+z),z,r,odd)+((act,M) if need else ())
two=patch(10,[(DofE(mp.mpf("0.5")),mp.mpf("2e6"),30,0),(mp.mpf("0.06"),mp.mpf("5e5"),60,90)],[mp.mpf("1e6")])
lam=mp.mpf("0.001")
for nm,p in (("i",P1()),("ii",P2()),("iii",P3()),("two kinds",two)):
    print(f"== patch {nm}: slow-motion form A {[f(x,10) for x in newton('A',p)]}  form B {[f(x,10) for x in newton('B',p)]}")
    for form in "AB":
        for var,l,g in (("helper",0,"h"),("helper",0,"iso"),("lam",lam,"h"),("mult",0,"h")):
            d,z,r,odd=roots10(var,form,l,p,g)
            print(f"   form {form} {var:6s} {g:3s} degree {d} zero {z} matter {[f(x/p['rt'],11) for x in r if abs(x)<1e-3]} waves w^2/k^2-1 {['%.0e'%float((x-1).real) for x in r if abs(x-1)<1e-3]} extra {[f(x,6) for x in r if abs(x)>1e-3 and abs(x-1)>1e-3]}",flush=True)
print("== size of the helper in matter's own motions: ripple of height rho'/rho = 1 of all matter's displacement; rate = |w|")
for nm,p in (("i",P1()),("iii",P3())):
    for var,l in (("helper",0),("lam",lam)):
        d,z,r,odd,act,M=roots10(var,"A",l,p,need=True)
        for x in [y for y in r if abs(y)<1e-3]:
            w=mp.sqrt(x); A=mp.matrix(at(MP,M,w)); j=act.index("x02"); n_=len(act); idx=[a for a in range(n_) if a!=j]
            B_=mp.matrix(n_-1,n_-1); b_=mp.matrix(n_-1,1)
            for a,ia in enumerate(idx):
                b_[a]=-A[ia,j]
                for c_,ic in enumerate(idx): B_[a,c_]=A[ia,ic]
            s_=mp.lu_solve(B_,b_); v=dict(zip([act[a] for a in idx],s_))
            K=abs(-mp.mpc(0,1)*w*(v["h00"]+v["h11"])/2-mp.mpc(0,1)*v["B2"])          # K = h'/2 - div B
            print(f"   patch {nm} {var:6s} w^2/(4piG rho) {f(x/p['rt'],7)}: N ripple {f(abs(v['N']),4)}, K/|w| {f(K/abs(w),4)}"+(f", div L/|w| {f(abs(v['L2'])/abs(w),4)}" if var=="helper" else ""))
print("== form B with helper, momentum held by hand (not balanced): w^17 coefficient over w^16, against rho v (J) and against the push squared (a^2)")
def c17(form,var,l,r,v,a):
    k_=dict(kind(n1,F(1),**fre)); k_.update(rho=r,P0=k_["P0"]*a,W0=k_["W0"]*a*a,W1=k_["W1"]*a,v=(v*F(6,7),v*F(2,7),v*F(3,7)))
    act,M=ripple(Exact,var,form,l,[k_],[dict(rho=r)]); p=charpoly(Exact,M,20); return float(p[17].r/p[16].r)
r0,a0_=F(1,10**8),F(1,10**6); v1,v2=F(3,5),F(20,101)
for form,var,l in (("B","helper",0),("A","lam",F(1,1000)),("A","helper",0)):
    b0=c17(form,var,l,r0,v1,a0_)
    print(f"   form {form} {var}: {b0:.3e};  rho x 1/10: ratio {c17(form,var,l,r0/10,v1,a0_)/b0 if b0 else 0:.4f};  a x 1/10: ratio {c17(form,var,l,r0,v1,a0_/10)/b0 if b0 else 0:.4f};  v 0.6 -> 0.198: ratio {c17(form,var,l,r0,v2,a0_)/b0 if b0 else 0:.4f}",flush=True)

"""R1, R3, R6: exact counts (fractions).  extra = degree in w minus 2*(2 + 3 per dust)."""
from t10_equations import *
from t1_count import kind,angles
from patches import push,DofE,mp
import time
def show(tag,var,form,lam,ks,os_,gauge="h",ret=False):
    act,M=ripple(Exact,var,form,lam,ks,os_,gauge); bad=hermitian(Exact,act,M); nd=len(ks)+len(os_)
    p=charpoly(Exact,M,2*(2+3*nd)+6); nz=[i for i,c in enumerate(p) if not c.zero()]
    d=nz[-1] if nz else None; ex=None if d is None else d-2*(2+3*nd)
    print(f"{tag:44s} {var:6s} {gauge:3s} self-adjoint {'yes' if not bad else 'NO'}  degree {d}  extra frequencies {ex} (motions {None if ex is None else ex/2})  odd powers {'yes' if any(i%2 for i in nz) else 'none'}",flush=True)
    return p
fr=lambda x:F(int(mp.nint(mp.mpf(x)*10**12)),10**12)
s,ds,w=push(mp.mpf("0.055")); wall=dict(P0=F(55,1000),W0=fr(w),W1=fr(s),W2=fr(ds))
s,ds,w=push(DofE(mp.mpf("0.3"))); fre=dict(P0=fr(DofE(mp.mpf("0.3"))),W0=fr(w),W1=F(3,10),W2=fr(ds))
n1=(F(2,7),F(3,7),F(6,7)); n2=(F(-3,5),F(0),F(4,5)); L=F(1,1000)
if __name__=="__main__":
    sc=F(1,10**6); o=dict(rho=F(1,9)*sc*sc)
    print("known: "); show("vacuum","helper","A",0,[],[]); show("one dust, no push","helper","A",0,[],[o])
    for form in "AB":
        print(f"== form {form}")
        for a,n in angles.items():
            for g in ("h","iso"): show(f"{form} free {a}","helper",form,0,[kind(n,sc,**fre)],[o],g)
            show(f"{form} wall {a}","helper",form,0,[kind(n,sc,**wall)],[o])
        show(f"{form} below the wall, between","helper",form,0,[kind(angles['between'],sc,F(3,100),F(0),F(0),F(0))],[o])
        show(f"{form} two kinds (one in the wall)","helper",form,0,[kind(n1,sc,**fre),kind(n2,sc,rho=F(1,5),**wall)],[o])
    print("== streaming (t7): calm charge at 3/5 c; momentum balanced by ordinary dust at 5/13 c the other way")
    V=lambda q,s=1:tuple(s*q*x for x in (F(6,7),F(2,7),F(3,7))); r=F(1,7)*sc*sc; ob=r*F(5,4)*F(3,5)/(F(13,12)*F(5,13))
    for form in "AB":
        for var,lam in (("helper",0),("lam",L),("mult",0)):
            show(f"{form} streaming, not balanced",var,form,lam,[kind(n1,sc,v=V(F(3,5)),**fre)],[o])
            show(f"{form} streaming, balanced",var,form,lam,[kind(n1,sc,v=V(F(3,5)),**fre)],[dict(rho=ob,v=V(F(5,13),-1))])
    for var,lam in (("lam",L),("mult",0)): show("A at rest, between",var,"A",lam,[kind(angles['between'],sc,**fre)],[o]); show("B at rest, between",var,"B",lam,[kind(angles['between'],sc,**fre)],[o])
    print("== does the count lean on the background held by hand?  top coefficient of det as the numbers shrink (1e-2, 1e-4, 1e-6), over its product with the field equations' own scale")
    for var,form,lam in (("helper","A",0),("helper","B",0),("mult","A",0),("lam","A",0)):
        o_=[]
        for e in (2,4,6):
            s_=F(1,10**e); act,M=ripple(Exact,var,form,lam,[kind(angles["between"],s_,**fre)],[dict(rho=F(1,9)*s_*s_)]); p=charpoly(Exact,M,20)
            while p[-1].zero(): p.pop()
            act1,M1=ripple(Exact,"lam",form,F(1),[kind(angles["between"],s_,**fre)],[dict(rho=F(1,9)*s_*s_)]); p1=charpoly(Exact,M1,20)
            while p1[-1].zero(): p1.pop()
            o_.append((len(p)-1,f"{float(p[-1].r/p1[-1].r):.3e}"))
        print(f"   {var} form {form} lam {lam}: (degree, top coefficient / that of lam = 1 without helper):",o_)

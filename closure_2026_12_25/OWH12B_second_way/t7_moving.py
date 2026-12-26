"""Moving matter, uniform: is the odd power of w (a half motion) real, or put in by a background whose momentum is not balanced?"""
from t0_known import *
from t1_count import kind
L=F(1,1000); n1=(F(2,7),F(3,7),F(6,7))
def V(q,s=1): return tuple(s*q*x for x in (F(6,7),F(2,7),F(3,7)))
g=lambda q:F(1)/{F(3,5):F(4,5),F(5,13):F(12,13)}[q]
sc=F(1,10**6); r=F(1,7)*sc*sc
v=F(3,5); w=F(5,13)
ob=r*g(v)*v/(g(w)*w)                      # ordinary dust the other way, so that the sum of rho gamma v is zero
none=lambda k_: dict(k_,P0=F(1,11)*sc,W0=F(0),W1=F(0),W2=F(0))
for form,ks,lab in (("A",none(kind(n1,sc,v=V(v))),"no push (W=0)"),("A",kind(n1,sc,v=V(v)),"push"),("B",kind(n1,sc,v=V(v)),"push")):
    show(f"form {form} {lab}, momentum not balanced",form,L,[ks],[dict(rho=F(1,9)*sc*sc)])
    show(f"form {form} {lab}, momentum balanced",form,L,[ks],[dict(rho=ob,v=V(w,-1))])
show("two ordinary dusts, not balanced","A",L,[],[dict(rho=r,v=V(v)),dict(rho=F(1,9)*sc*sc)])
show("two ordinary dusts, balanced","A",L,[],[dict(rho=r,v=V(v)),dict(rho=ob,v=V(w,-1))])
print("size of the w^17 coefficient over the w^16 one, form A with push, balanced; as the numbers shrink")
for e in (2,3,4,6):
    s=F(1,10**e); r=F(1,7)*s*s; ob=r*g(v)*v/(g(w)*w)
    for lab,ks in (("push",kind(n1,s,v=V(v))),("no push",dict(kind(n1,s,v=V(v)),W0=F(0),W1=F(0),W2=F(0)))):
        act,M,_,_=build(Exact,"A",L,[ks],[dict(rho=ob,v=V(w,-1))],"h"); p=charpoly(Exact,M,20)
        print(f"   1e-{e} {lab:8s}",[f"{float(p[i].r/p[16].r):.2e}" for i in (18,17,15)])

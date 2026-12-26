"""Q6 (two kinds in one place), counts in the wall and below it, moving matter, another zero of y, and what lam = 0 rests on."""
from patches import *
from t0_known import show
from t1_count import kind,angles
def fr(x): return F(int(mp.nint(mp.mpf(x)*10**12)),10**12)
print("== exact counts, small numbers (1e-6), lam=1/1000")
sc=F(1,10**6); o=dict(rho=F(1,9)*sc*sc); L=F(1,1000)
s,ds,w=push(mp.mpf("0.055")); wall=dict(P0=F(55,1000),W0=fr(w),W1=fr(s),W2=fr(ds))
s,ds,w=push(DofE(mp.mpf("0.3"))); fre=dict(P0=fr(DofE(mp.mpf("0.3"))),W0=fr(w),W1=F(3,10),W2=fr(ds))
for form in "AB":
    for a,n in angles.items(): show(f"form {form} wall {a}",form,L,[kind(n,sc,**wall)],[o])
    show(f"form {form} below the wall (W=0) between",form,L,[kind(angles['between'],sc,F(3,100),F(0),F(0),F(0))],[o])
n1=(F(2,7),F(3,7),F(6,7)); n2=(F(-3,5),F(0),F(4,5))
for form in "AB":
    show(f"form {form} two kinds, one in the wall, 1 ordinary",form,L,[kind(n1,sc,**fre),kind(n2,sc,rho=F(1,5),**wall)],[o])
v=tuple(F(3,5)*x for x in (F(6,7),F(2,7),F(3,7)))
for form in "AB":
    show(f"form {form} calm charge moving at 3/5 c, uniform",form,L,[kind(n1,sc,v=v,**fre)],[o])
    show(f"form {form} y=1/50 at the centre of the patch",form,L,[kind(n1,sc,**fre)],[o],Y0=F(1,50))
print("\n== what the count at lam = 0 rests on: highest coefficient of det at lam=0 over the one at lam=1/1000")
for form in "AB":
    for a,n in angles.items():
        r=[]
        for sc_ in (F(1,10**2),F(1,10**4),F(1,10**6)):
            oo=dict(rho=F(1,9)*sc_*sc_); cs=[]
            for l in (F(0),L):
                act,M,_,_=build(Exact,form,l,[kind(n,sc_,**fre)],[oo],"h"); p=charpoly(Exact,M,20)
                while p[-1].zero(): p.pop()
                cs.append((len(p)-1,p[-1].r))
            r.append(f"{float(cs[0][1]/cs[1][1]):.2e}")
        print(f"   form {form} {a:8s} numbers of size 1e-2,1e-4,1e-6 squared in rho:",r)
print("\n== Q6 real numbers: wavelength 10 kpc")
lam=mp.mpf("0.001")
p=patch(10,[(DofE(mp.mpf("0.5")),mp.mpf("2e6"),30,0),(mp.mpf("0.06"),mp.mpf("5e5"),60,90)],[mp.mpf("1e6")])
for q in p["kinds"]: print("   kind: D",f(q["D"],8),"s",f(q["s"],8),"ds/dD",f(q["ds"],8),"n",[f(x,5) for x in q["n"]],"share of density",f(q["rho"]/p["rt"],6))
for form in "AB":
    print(f"  form {form} slow-motion limit:",[f(x,9) for x in newton(form,p)])
    for g in ("h","iso"):
        deg,z,r,odd=roots(form,lam,p,g)
        print(f"   gauge {g}: degree {deg} zero {z}; matter w^2/(4piG rho_tot):",[f(x/p['rt'],9) for x in r if abs(x)<1e-3],"others w^2/k^2:",[f(x,7) for x in r if abs(x)>=1e-3],flush=True)
print("\n== y at the centre of the patch = 1e-6 c^2, patches i, iii, form A")
for nm,pf in (("i",P1),("iii",P3)):
    p=pf(); r=roots("A",lam,p,"h",Y0=mp.mpf("1e-6"))[2]; print("  ",nm,[f(x/p['rt'],10) for x in r if abs(x)<1e-3])
print("\n== form A along the wall: Q (push over own pull, 1 = free-fall rate of its own density) at 0 and 90 degrees")
for D_ in ("0.0371","0.042","0.05","0.0556","0.06","0.07","0.0740"):
    s,ds,w=push(mp.mpf(D_)); print(f"   D={D_}: along {f(ds,6)}  across {f(s/mp.mpf(D_),6)}")

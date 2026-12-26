"""Q2 and Q3: frequencies on the three patches, form A and form B, two gauges."""
from patches import *
import time
lam=mp.mpf("0.001")
for nm,pf in (("i",P1),("ii",P2),("iii",P3)):
    p=pf(); q=p["kinds"][0]
    print(f"\n=== patch {nm}: a/k={f(p['a'],6)}  4piG rho/k^2={f(p['rt'],6)}  D={f(q['D'],8)} s={f(q['s'],8)} ds/dD={f(q['ds'],8)}")
    for form in "AB":
        print(f" form {form}: slow-motion limit w^2/(4piG rho_tot):",[f(x,12) for x in newton(form,p)])
        for g in ("h","iso"):
            t=time.time(); deg,z,r,odd=roots(form,lam,p,g)
            print(f"   gauge {g:2s} degree {deg}, zero roots(w^2) {z}, odd {f(odd,2)} [{time.time()-t:.0f}s]")
            print("     w^2/(4piG rho_tot):",[f(x/p['rt'],12) for x in r if abs(x)<mp.mpf('1e-2')])
            print("     w^2/k^2 - 1 or w^2/k^2:",[("1%+.1e"%float((x-1).real)) if abs(x-1)<1e-3 else f(x,8) for x in r if abs(x)>=mp.mpf('1e-2')],flush=True)
        if form=="B":
            c2=q["n"][2]**2; s2=1-c2; km=4*p["a"]**2*q["s"]*q["D"]*s2/(c2+s2*q["D"]*q["ds"]/q["s"])
            print("     extra motion by hand (no matter): w^2/k^2 = lam/(2+3 lam)*(4/(kappa mu) - 1) =",f(lam/(2+3*lam)*(4/km-1),8))

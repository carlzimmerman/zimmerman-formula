"""The upper half of the wall (D=0.06), form B: an angle where the flux equation has no answer; and form A at the same places."""
from patches import *
lam=mp.mpf("0.001"); s,ds,w=push(mp.mpf("0.06")); print("bad angle by hand:",f(mp.degrees(mp.atan(mp.sqrt(-s/mp.mpf("0.06")/ds))),8))
for th in ("10","30","37","37.8","38","39","45","80"):
    p=patch(10,[(mp.mpf("0.06"),mp.mpf("3e3"),mp.mpf(th),0)],[mp.mpf("1e4")]); o=[]
    for form in "AB":
        r=roots(form,lam,p)[2]; o.append(("form "+form,[f(x/p["rt"],6) for x in r if abs(x)<1e-3],[f(x,5) for x in r if abs(x)>10]))
    print("  angle",th,o,flush=True)
print("steepest place, D just above D0/2, along the flux, form A:")
p=patch(10,[(mp.mpf("0.0371"),mp.mpf("3e3"),0,0)],[mp.mpf("1e4")]); print("  ",[f(x/p["rt"],8) for x in roots("A",lam,p)[2] if abs(x)<1e-3])

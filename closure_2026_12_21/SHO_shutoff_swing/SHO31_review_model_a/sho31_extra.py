#!/usr/bin/env python3
"""SHO31 extra, reads this lane's json only: a0 tolerance at the kept length, field range of the window, clusters without the hard cases."""
import json,math,numpy as np
from scipy.optimize import brentq
import own
T=json.load(open("sho31_tables.json")); OUT=[]
def P(s): print(s); OUT.append(s)
for f,k,l,b in (("canonical","can",6.978,(1.1614,1.1814)),("alt","alt",7.234,(1.1917,1.2267))):
    J=json.load(open(f"g2_{f}.json")); r=[J["a0 -1 sigma (16.4 per cent)"],J["model A, record's field"],J["a0 +1 sigma (16.4 per cent)"]]; x=[-16.4,0,16.4]; q=np.linspace(-16.4,16.4,3281)
    c={w:np.polyval(np.polyfit(x,[np.mean(a[w]) for a in r],2),q) for w in("S4","EXT")}; c["mean52"]=np.polyval(np.polyfit(x,[np.mean(a["S4"]+a["EXT"]+a["N310001"]+a["N310002"]) for a in r],2),q); c2=np.polyval(np.polyfit(x,[a["chi2"] for a in r],2),q)
    for g in (1.778e-10,1.9e-10):
        top=100*(brentq(lambda s:own.solar(k,l,g,"actual",own.A0[k]*s)["Saturn"]-1,.8,1.6)-1)
        for nm,ws in (("record's two settings",("S4","EXT")),("mean of 52",("mean52",))):
            ok=q[np.all([(c[w]>=b[0])&(c[w]<=b[1]) for w in ws],0)&(c2<=14.067)&(q<=top)]
            P(f"[{f}] length kept, Saturn at {g*1e10:.3f} (allows a0 up to {top:+.1f} per cent), G2 at 1.9, {nm}: a0 may move from {ok.min():+.1f} to {ok.max():+.1f} per cent" if len(ok) else f"[{f}] {nm}: none")
    for nm,w in T["window"].items():
        if nm.startswith(f):
            fs=[float(g) for g,v in w.items() if v]; wd={g:v[1]-v[0] for g,v in w.items() if v}; m=max(fs)
            P(f"[{nm}] a length exists for one common field from {min(fs):.2f} to {m:.2f}; the Sun's measured 2.32 +- 0.16 is {(2.32-m)/0.16:.1f} sigma above the top; widest {max(wd.values()):.2f} kAU, at 1.90 {wd.get('1.9',0):.2f} kAU")
    rows=[t for t in T[f"gc|{f}"]["rows"] if t[0][:5] in("Pal 3","Crate","Pyxis")]; A=np.array([t[1:] for t in rows]); w2=(A[:,4]/A[:,3]/math.log(10))**2+.075**2
    P(f"[{f}] Pal 3, Crater, Pyxis (4 bins): chi2 law, model A, Newton = "+", ".join(f"{np.sum(np.log10(A[:,3]/A[:,j])**2/w2):.1f}" for j in(5,6,7)))
    B=J["model A, record's field"]["template"]; P(f"[{f}] predicted speed excess in the seven separation bins: "+" ".join(f"{t:.3f}" for t in B)+"; measured 0.031 0.029 0.081 0.063 0.073 0.049 0.104")
open("sho31_extra.out","w").write("\n".join(OUT)+"\n")

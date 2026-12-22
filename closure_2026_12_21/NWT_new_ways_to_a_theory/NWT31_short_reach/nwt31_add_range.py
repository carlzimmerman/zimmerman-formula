#!/usr/bin/env python3
"""NWT31 addendum by the coordinating session, after the lane had closed: the ranges between 2 Mpc and no end, which step 3 did not try, for the yielding rule at s 1, concentration 0.8.
nwt31_add_range.py FOOT [factor on the web field]. Growth lines as in step 3 (matter 1.29 per cent, gas 5). L = linear length today; at the lenses (z 0.27) it is L / E^(power / 2), and the discs use today's.
Post hoc; sets no word. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE_=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE_); sys.dont_write_bytecode=True
src=open(os.path.join(HERE_,"nwt31_step3.py")).read(); src=src[:src.index('P("NWT31 step 3. Growth over')]
exec(compile(src,"s3","exec"),globals())
f=sys.argv[1]; fac=float(sys.argv[2]) if len(sys.argv)>2 else 1.0; a0=A0[f]; HC=n["hc"]; E=lambda z: float(n["E2"](1/(1+z)))**.5; KP=3.0856775814913673e19
xi_of=lambda L:(KP*1000/(L*KP)/HC)**2/4.5
LINE=.0129
def ok(L,p,rule):
    g=big(a0,rule,xi=xi_of(L),p=p,fac=fac); return g[0]<=LINE and g[1]<=.05, g
def rows(L0,p,cf=.8,s=1.0):
    o={}
    Ll=L0/E(.27)**(p/2)
    for v in ("main","ext"):
        SS=dict(arm="M",ruler="kpc",val=float(Ll),s=s,cf=cf,**VAR[v]); k=kids(SS,f); o[v]=(k[0],k[1],li(SS,f)[0])
    S0=dict(arm="M",ruler="kpc",val=float(L0),s=s,cf=cf,**VAR["main"]); return Ll,g10a(S0,f),o
print(f"[{f}] web field x {fac:.2g}; E(0.27) = {E(.27):.3f}; yielding rule, s 1, concentration 0.8; L = linear length today, L_lens at z 0.27",flush=True)
for L in (2e3,5e3,1e4,2e4,5e4,1e7) if fac==1 else ():
    r=rows(L,0); print(f"[{f}] p 0 L {L:<8g}: G10a {r[1]:.4f} | cut at R200 KRR {r[2]['main'][0]:.0f} raw {r[2]['main'][1]:.1f} Li {r[2]['main'][2]:.1f} | long lump KRR {r[2]['ext'][0]:.0f} raw {r[2]['ext'][1]:.1f} Li {r[2]['ext'][2]:.1f}",flush=True)
for p in (2,4,6,8,10,12):
    lo,hi=2.0,5.5
    if ok(10**hi,p,"yield")[0]: lo=hi
    elif not ok(10**lo,p,"yield")[0]: print(f"[{f}] power {p}: no length passes growth",flush=True); continue
    else:
        for _ in range(9):
            m=.5*(lo+hi); lo,hi=(m,hi) if ok(10**m,p,"yield")[0] else (lo,m)
    L=10**lo; g=ok(L,p,"yield")[1]; r=rows(L,p); print(f"[{f}] power {p}: longest L today {L:.0f} kpc (xi {xi_of(L):.2g}; matter +{100*g[0]:.2f}, gas +{100*g[1]:.1f}), at the lenses {r[0]:.0f}: G10a {r[1]:.4f} | cut KRR {r[2]['main'][0]:.0f} raw {r[2]['main'][1]:.1f} Li {r[2]['main'][2]:.1f} | long KRR {r[2]['ext'][0]:.0f} raw {r[2]['ext'][1]:.1f} Li {r[2]['ext'][2]:.1f}",flush=True)

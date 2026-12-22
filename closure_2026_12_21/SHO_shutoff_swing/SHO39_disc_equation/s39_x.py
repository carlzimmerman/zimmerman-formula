"""SHO39: set X beside the test (galaxies without a resolution statement; decides nothing). Written AFTER the opening, because the committed scripts leave class X out by default (DEPARTURES.md).
Same quantities and frozen finalists, points of class X, no beam correction (none is stated).   s39_x.py"""
import numpy as np, s39_fit as F, s39_ord as O, s39_final as Z, s39_cand as K
assert Z.frozen(); T=Z.T; N=F.names("X"); CUT={"clean":O.CLEAN,"clean inside":O.SAM["clean inside"],"edge-on inside":O.SAM["edge-on inside"],"beyond":F.OUT,"all":None}
for z,c in CUT.items():
    S=F.build(N,tabs=[T]+[K.FIN[f] for f in K.FIN]+[O.ordfix("10")],cut=c,cls="X",blur=False); n=len(K.FIN); A=lambda *v:[*v,1.]
    if len(S)<6: print(z,"too few galaxies",len(S)); continue
    r=F.fit(S,A=A(None,*[0.]*n),q=None); a0=F.fit(S,A=A(0.,*[0.]*n),q=None); a1=F.fit(S,A=A(1.,*[0.]*n),q=None); i=r["keys"].index("A0"); o=f"{z:15s} {r['n']} gal {r['pts']} pts | size A of the action's disc effect {r['val'][i]:+.2f} +- {r['err'][i]:.2f}, action minus round {a1['f']-a0['f']:+.0f}"
    for j,f in enumerate(K.FIN):
        c1=F.fit(S,A=A(0.,*[float(k==j) for k in range(n)]),q=None); e=np.array(a0["each"])-np.array(c1["each"]); o+=f" | {f} over round {e.sum():+.1f} = {e.sum()/(e.std()*np.sqrt(len(e))):+.1f} errors"
    print(o,flush=True)

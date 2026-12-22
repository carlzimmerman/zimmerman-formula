#!/usr/bin/env python3
"""ENV1 blind, step 4: DESI against the box. python3 b_real.py FLOOR (10 is the main floor, 10.4 the other) -> b_real_FLOOR.out. Run only after the controls are committed."""
from b_rows import *
import time, json
F = float(sys.argv[1]); t0 = time.time(); c = ready(load_sky()); ch = {}; O = []; J = {}
def P(s): print(s, flush=True); O.append(s)
def go(tag, key="W", keep=None, show=False, **k):
    s, b = measure(c, F, cache=ch, **k); q = scores(s, b, key, keep=keep); P(line(tag, q)); J[tag] = {a: [q[a]["A"], q[a]["err"], word(q[a]["A"], q[a]["err"])] for a in ("A_in", "A_out")}
    if show: P(detail(s, b, q))
    return q
P(f"ENV1 blind second program, floor log star mass {F}, sky z 0.05 to {float(c['zlim'](F)):.3f}. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED")
q4 = go("control 4: all galaxies, no loneliness rule", rule=False, show=True); q4n = go("control 4: the same, plain counts", "N", rule=False)
m = go("MAIN", show=True); w = [word(m[a]["A"], m[a]["err"]) for a in ("A_in", "A_out")]
P(f"MAIN divided by control 4: A_in {m['A_in']['A'] / q4['A_in']['A']:.3f}, A_out {m['A_out']['A'] / q4['A_out']['A']:.3f}")
R = [("window 2000 km/s", dict(dv=2000.)), ("plain counts", dict(key="N")), ("box masses +0.05 dex", dict(dm=.05)), ("box masses -0.05 dex", dict(dm=-.05)), ("no thinning, weights on the sky", dict(thin=False)), ("lenses with DESI redshifts only", dict(only0=True)),
     ("sky north", dict(keep=c["pnorth"])), ("sky south", dict(keep=~c["pnorth"])), ("line of sight x", dict(axes=(0,))), ("line of sight y", dict(axes=(1,))), ("line of sight z", dict(axes=(2,))), ("box velocities left out", dict(vel=False))]
for t, k in R: go(t, **k)
P("rows of this program's own, no say in FRAGILE:"); go("clause not copied in the box", clause=False); go("box with its own H0 67.8", own_h=True); go("box left at its own z 0.186", epoch="box"); go("both of these, the letter of section 3", own_h=True, epoch="box"); go("neighbours the rule allows only", allowed=True, show=True); go("the same, plain counts", "N", allowed=True)
for i, a in enumerate(("A_in", "A_out")): bad = [t for t, _ in R if J[t][a][2] != w[i]]; P(f"{a}: {w[i]}; rows with another word: {', '.join(bad) if bad else 'none'} (the other floor is in the other file)")
P(f"[{time.time() - t0:.0f} s]"); open(os.path.join(HERE, f"b_real_{F:g}.out"), "w").write("\n".join(O) + "\n"); json.dump(J, open(os.path.join(HERE, f"b_real_{F:g}.json"), "w"), indent=1)

#!/usr/bin/env python3
"""NWT20 test 2 (branch C): the full amount of cold dark energy, falling differently.  C1 cold repels itself; C2 cold falls less than baryons.
Two-fluid growth in N = ln a (X22 / X57 form and constants).  NWT20_MUTATE=1: the forest line is dropped."""
import os, sys, json, math; import numpy as np; from scipy.integrate import solve_ivp
MUT = os.environ.get("NWT20_MUTATE") == "1"; HERE = os.path.dirname(os.path.abspath(__file__))
OB = 0.0493; OC = 5.364 * OB; OM = OB + OC; OL = 1 - OM; HH = 0.674; FC, FB = 5.364 / 6.364, 1 / 6.364
def grow(cc=lambda a: 1.0, cb=lambda a: 1.0, bc=lambda a: 1.0, zs=(3.0, 0.0), ai=1e-3):
    """cc: pull of cold on cold; cb: of baryons on cold; bc: of cold on baryons (1 = gravity)"""
    def rhs(N, y):
        a = math.exp(N); E2 = OM * a ** -3 + OL; o = OM * a ** -3 / E2; d = 2 - 1.5 * o
        return [y[1], -d * y[1] + 1.5 * o * (FC * cc(a) * y[0] + FB * cb(a) * y[2]), y[3], -d * y[3] + 1.5 * o * (FC * bc(a) * y[0] + FB * y[2])]
    t = sorted(-math.log(1 + z) for z in zs); s = solve_ivp(rhs, (math.log(ai), 1e-9), [ai] * 4, method="LSODA", rtol=1e-8, atol=1e-13, t_eval=t, max_step=0.02)
    return {round(math.exp(-N) - 1, 6): (s.y[0][i], s.y[2][i], FC * s.y[0][i] + FB * s.y[2][i]) for i, N in enumerate(t)}
ref = grow(); print(f"reference: total lump size today {ref[0.0][2]:.6f} (X22 0.787089)"); ka = abs(ref[0.0][2] - 0.787089) < 2e-5; out = {"KA": ref[0.0][2]}
K = 5.0; LAM = 0.01127
print("C1 self-repulsion with range 11.27 kpc (median outermost SPARC radius), forest at k = 5 h/Mpc")
c1 = {}
for foot, mu in (("canonical", 0.0354), ("alt", 0.0049)):
    A = 1 / mu + 1; S = lambda a: 1 / (1 + (a / (K * HH * LAM)) ** 2)
    g = grow(cc=lambda a: 1 - A * S(a)); zz = {z: 1 - A * S(1 / (1 + z)) for z in (3, 10, 30)}; b = g[3.0][1] / ref[3.0][1]
    ok = MUT or b >= 0.9
    c1[foot] = dict(A=A, net=zz, baryon_ratio_z3=b, passes=bool(ok))
    print(f"  {foot}: strength needed {A:.0f} x gravity; net self-pull at z = 3 / 10 / 30: " + " / ".join(f"{v:+.1f}" for v in zz.values()) + f"; forest lumps at z = 3 are {b:.3f} of normal: {'pass' if ok else 'FAIL'}")
out["C1"] = c1
print("C2 cold falls with eta x the pull (the pull it exerts on baryons unchanged); a one-sigma galaxy lump is 3.26 today"); c2 = []
def row(name, e):
    g = grow(cc=e, cb=e); b3 = g[3.0][1] / ref[3.0][1]; c0 = 3.26 * g[0.0][0] / ref[0.0][0]; s8 = g[0.0][2] / ref[0.0][2]
    ok = ((MUT or b3 >= 0.9), c0 < 1.686, (MUT or s8 >= 0.9)); c2.append(dict(name=name, forest=b3, galaxy=c0, s8=s8, ok=[bool(x) for x in ok]))
    return b3, c0, s8, ok
for n, e in [(f"eta {x:.2f} always", (lambda a, x=x: x)) for x in (1, .95, .9, .8, .7, .6, .5, .3, .1, 0)] + [(f"eta {x:.1f} after z = 3", (lambda a, x=x: x if a > .25 else 1.)) for x in (.5, 0, -1, -2, -4)]:
    b3, c0, s8, ok = row(n, e); print(f"  {n:22s} forest {b3:.3f}  galaxy lump {c0:6.2f} (must stay < 1.686)  large scales {s8:.3f}  " + "/".join("pass" if x else "FAIL" for x in ok))
both = [r["name"] for r in c2 if all(r["ok"])]; out["C2"] = c2; out["C2_all_three"] = both
word = "C FAILS" if not both and not any(v["passes"] for v in c1.values()) else "C HAS A SURVIVOR"
print("  all three lines met by: " + (", ".join(both) or "none")); print("WORD:", word, "| control", "PASS" if ka else "FAIL"); out["word"] = word
json.dump(out, open(os.path.join(HERE, "nwt20_fall" + ("_MUTATE" if MUT else "") + ".json"), "w"), indent=1); sys.exit(0 if word == "C FAILS" and ka else 1)

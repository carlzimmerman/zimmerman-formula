"""D0PN3: vacuum wave speeds of Form D0's corner. Criteria D0PN3_CRITERIA.md. Imports d0pn1.py unchanged."""
import json, os, sys, itertools, random
import sympy as sp
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, "..", "D0PN1_form_d0_alpha2_with_source"))
import d0pn1 as M
MUT = os.environ.get("MUTATE") == "1"
LG, G1 = M.grav_quadratic()
s = sp.Symbol("s")

def speeds(cc, scalar, extra):
    L = (LG + M.aether_scalar_quadratic(G1, cc, scalar)).subs({M.S4: -1}).subs(extra)
    _, unk, alg, amp = M.solve(L, "vac")
    eqs = [sp.expand(e.subs({M.rho: 0, M.vx: 0}).subs(M.vz, s).subs(M.k, 1)) for e in alg]
    J = sp.Matrix([[sp.diff(e, u) for u in unk] for e in eqs])
    cols = [j for j in range(J.cols) if any(x != 0 for x in J.col(j))]  # drop fields absent from the theory
    J = J.extract(list(range(J.rows)), cols); unk = [unk[j] for j in cols]
    rows = [i for i in range(J.rows) if any(x != 0 for x in J.row(i))]
    g = None
    for sub in itertools.combinations(rows, len(unk)):
        d = sp.factor(J.extract(list(sub), list(range(len(unk)))).det())
        if d == 0:
            continue
        g = d if g is None else sp.gcd(g, d)
        if g is not None and sp.degree(g, s) <= 6:
            pass
    P = sp.Poly(sp.factor(g), s)
    roots = sorted(set(sp.nsimplify(r**2) for r in sp.roots(P, s, multiple=True) if r != 0), key=lambda x: float(x))
    return roots, str(sp.factor(g))

def ref(C1, C2, C3, C4):
    c13, c14, c123 = C1 + C3, C1 + C4, C1 + C2 + C3
    return sorted(set([1 / (1 - c13), (2 * C1 - C1**2 + C3**2) / (2 * c14 * (1 - c13)),
                       c123 * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * C2))]), key=float)

R = sp.Rational
res = {"mutate": MUT}
ctl, ok = [], True
for pt in [(R(1, 7), R(2, 9), R(1, 11), R(1, 13)), (R(3, 10), R(1, 5), R(-1, 8), R(1, 6)), (R(1, 20), R(3, 7), R(2, 15), R(-1, 9))]:
    mine, poly = speeds(pt, False, {})
    want = ref(*pt)
    good = sorted(mine, key=float) == want
    ok &= good
    ctl.append(dict(point=[str(p) for p in pt], mine=[str(x) for x in mine], ref=[str(x) for x in want], match=good))
res["control"] = ctl
res["control_pass"] = ok
if not ok:
    res["verdict"] = "GRADER FAILED"; print(json.dumps(res, indent=1)); sys.exit(1)
c3s = 1 if MUT else -1
pts = {"P1": {M.KB: R(1, 100000), M.lam: sp.nsimplify(1.01 * 5.333e5), M.K2: R(1264010), "c2": R(759, 10000)},
       "P2": {M.KB: R(1, 100000), M.lam: sp.nsimplify(1.01 * 5.333e5), M.K2: R(1264010), "c2": R(1)}}
for name, p in pts.items():
    c2v = p.pop("c2")
    roots, poly = speeds((M.KB, c2v, c3s * M.KB, 0), True, p)
    rf = [float(r) for r in roots]
    tensor = any(r == 1 for r in roots)
    nont = [r for r in roots if r != 1]
    out = dict(s2=[f"{x:.6g}" for x in rf], gcd_poly=poly[:300],
               GW170817="PASSES" if tensor else "FAILS",
               frequencies="REAL FREQUENCIES" if all(x >= 0 for x in rf) else "GRADIENT UNSTABLE",
               cherenkov="NO CHERENKOV" if all(float(x) >= 1 for x in nont) else "CHERENKOV FAILS")
    sub1 = [f"{float(x):.6g}" for x in nont if float(x) < 1]
    out["subluminal_s2"] = sub1
    res[name] = out
print(json.dumps(res, indent=1))

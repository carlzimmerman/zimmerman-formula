"""D0PN1 D1 (post result): the slow-motion limit at c2 = 0. Departure: D0PN1_DEPARTURES_D1_POST_RESULT.md."""
import json, os, sys, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d0pn1 as M
LG, G1 = M.grav_quadratic()
res = {}
def solve_at(c2v, vzv=None):
    L = (LG + M.aether_scalar_quadratic(G1, (M.KB, c2v, -M.KB, 0), True)).subs({M.S4: -1})
    if vzv is not None:
        L = L.subs(M.vz, vzv)
    sol, unk, alg, amp = M.solve(L, "d1")
    return dict(zip(unk, list(sol)[0])), amp
for lab, c2v in (("c2=0", 0), ("c2=1/10", sp.Rational(1, 10))):
    d, amp = solve_at(c2v)
    az = sp.together(d[amp["az"]].subs(M.vx, 0))
    lead = sp.series(az, M.vz, 0, 2).removeO()
    order = min(sp.Poly(sp.expand(lead * M.vz**3), M.vz).monoms())[0] - 3 if lead != 0 else None
    h00 = sp.limit(sp.together(d[amp["h00"]].subs(M.vx, 0)), M.vz, 0)
    res[lab] = dict(dAz_leading_power_of_vz=order, dAz_leading=str(sp.simplify(lead)),
                    GN_over_G_moving_v_to_0=str(sp.simplify(h00 / 2 * M.k**2 / (4 * sp.pi * M.rho) * 16 * sp.pi)))
# static source at c2 = 0: v = 0 imposed on the algebraic equations (bug fix: the first version zeroed v_z in L
# before the conservation substitution omega = k v_z, which left v_z in the "static" answer)
L0 = (LG + M.aether_scalar_quadratic(G1, (M.KB, 0, -M.KB, 0), True)).subs({M.S4: -1})
_, unk0, alg0, amp0 = M.solve(L0, "d1s")
alg_s = [sp.expand(e.subs({M.vz: 0, M.vx: 0})) for e in alg0]
sol_s = sp.linsolve(alg_s, unk0)
ds = dict(zip(unk0, list(sol_s)[0]))
free_s = sorted(str(x) for x in set().union(*[e.free_symbols for e in ds.values()]) if str(x).startswith("A_"))
res["c2=0_static_source"] = dict(GN_over_G=str(sp.simplify(ds[amp0["h00"]] / 2 * M.k**2 / (4 * sp.pi * M.rho) * 16 * sp.pi)),
                                 free=free_s, metric_free=any(str(x) in free_s for x in ds[amp0["h00"]].free_symbols))
jump = sp.simplify(sp.sympify(res["c2=0_static_source"]["GN_over_G"]) - sp.sympify(res["c2=0"]["GN_over_G_moving_v_to_0"])) != 0
if res["c2=0"]["dAz_leading_power_of_vz"] is not None and res["c2=0"]["dAz_leading_power_of_vz"] < 0 and jump:
    res["description"] = ("NO SLOW-MOTION LIMIT AT c2 = 0: the aether perturbation is O(1/v) and the metric jumps between a "
                          "static source and any moving one; the PPN expansion does not exist there")
else:
    res["description"] = "condition (iii) not met; no description added"
print(json.dumps(res, indent=1))

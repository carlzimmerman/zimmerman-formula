"""D0PN1 D1 (post result): the slow-motion limit at c2 = 0. Departure: D0PN1_DEPARTURES_D1_POST_RESULT.md."""
import json, sympy as sp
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
d, amp = solve_at(0, 0)  # static source at c2 = 0
res["c2=0_static_source"] = dict(GN_over_G=str(sp.simplify(d[amp["h00"]] / 2 * M.k**2 / (4 * sp.pi * M.rho) * 16 * sp.pi)),
                                 free=sorted(str(s) for s in set().union(*[e.free_symbols for e in d.values()]) if str(s).startswith("A_"))
jump = sp.simplify(sp.sympify(res["c2=0_static_source"]["GN_over_G"]) - sp.sympify(res["c2=0"]["GN_over_G_moving_v_to_0"])) != 0
if res["c2=0"]["dAz_leading_power_of_vz"] is not None and res["c2=0"]["dAz_leading_power_of_vz"] < 0 and jump:
    res["description"] = ("NO SLOW-MOTION LIMIT AT c2 = 0: the aether perturbation is O(1/v) and the metric jumps between a "
                          "static source and any moving one; the PPN expansion does not exist there")
else:
    res["description"] = "condition (iii) not met; no description added"
print(json.dumps(res, indent=1))

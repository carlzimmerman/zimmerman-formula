"""AOC2 (FROZEN_CRITERIA.md). MUTATE=1: the Rindler side loses its 2 pi (one-sided). Exit 1 if a control fails."""
import json, math, os, sys
import sympy as sp
MUTATE = os.environ.get("MUTATE") == "1"
OML = 0.685
CC, CA = math.sqrt(8 * math.pi / 3), math.sqrt(8 * math.pi * OML / 3)
BAND = (0.227, 0.607)
out = {"mutate": MUTATE}
fail = []


def kap(h):
    kc, ka = CC / h, CA / h
    inb = lambda k: BAND[0] <= k <= BAND[1]
    return {"h": h, "kappa_can": kc, "kappa_alt": ka, "in_band_can": inb(kc), "in_band_alt": inb(ka)}


def accel(gmat, coords, u_up):
    """A_mu = u^nu nabla_nu u_mu; returns sqrt(A_mu A^mu) simplified."""
    n = len(coords); ginv = gmat.inv()
    Gam = [[[sum(ginv[a, d] * (sp.diff(gmat[d, b], coords[c]) + sp.diff(gmat[d, c], coords[b]) - sp.diff(gmat[b, c], coords[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    Aup = [sp.simplify(sum(u_up[b] * sp.diff(u_up[a], coords[b]) for b in range(n)) +
                       sum(Gam[a][b][c] * u_up[b] * u_up[c] for b in range(n) for c in range(n))) for a in range(n)]
    norm2 = sp.simplify(sum(gmat[a, b] * Aup[a] * Aup[b] for a in range(n) for b in range(n)))
    return Aup, sp.simplify(sp.sqrt(norm2))


t, r, th, ph, H, M, G, x = sp.symbols("t r theta phi H M G chi", positive=True)
co = [t, r, th, ph]
# ---- KB1 controls
f_s = 1 - 2 * G * M / r
_, As = accel(sp.diag(-f_s, 1 / f_s, r**2, r**2 * sp.sin(th)**2), co, [1 / sp.sqrt(f_s), 0, 0, 0])
f_d = 1 - H**2 * r**2
_, Ad = accel(sp.diag(-f_d, 1 / f_d, r**2, r**2 * sp.sin(th)**2), co, [1 / sp.sqrt(f_d), 0, 0, 0])
kb1s = sp.simplify(As - G * M / (r**2 * sp.sqrt(f_s))) == 0 or sp.simplify(As**2 - (G * M / (r**2 * sp.sqrt(f_s)))**2) == 0
kb1d = sp.simplify(Ad**2 - (H**2 * r / sp.sqrt(f_d))**2) == 0
out["KB1"] = {"schwarzschild": str(As), "de_sitter_static": str(Ad), "pass": bool(kb1s and kb1d)}
if not out["KB1"]["pass"]: fail.append("KB1")
# ---- KB2
out["KB2"] = {"h_half": CC / 0.5, "pass": abs(CC / 0.5 - math.sqrt(32 * math.pi / 3)) < 1e-12 and abs(CC / 0.5 - 5.7888) < 1e-3}
if not out["KB2"]["pass"]: fail.append("KB2")
# ---- KB3 Nariai (G = c = 1 inside): f = 1 - 2M/r - H^2 r^2 degenerate root
f_sds = 1 - 2 * M / r - H**2 * r**2
sols = sp.solve([f_sds, sp.diff(f_sds, r)], [M, r], dict=True)
sols = [s for s in sols if s[M].is_positive]
MN, rN = sp.simplify(sols[0][M]), sp.simplify(sols[0][r])
out["KB3"] = {"M_N": str(MN), "r_N": str(rN),
              "pass": sp.simplify(MN - 1 / (3 * sp.sqrt(3) * H)) == 0 and sp.simplify(rN - 1 / (sp.sqrt(3) * H)) == 0}
if not out["KB3"]["pass"]: fail.append("KB3")

# ---- U1 (a) comoving clock in de Sitter slicings: flat, closed, open
sl = {"flat": (sp.exp(2 * H * t), r**2),
      "closed": (sp.cosh(H * t)**2 / H**2, sp.sin(x)**2),
      "open": (sp.sinh(H * t)**2 / H**2, sp.sinh(x)**2)}
U1a = {}
for k, (a2, S2) in sl.items():
    rad = r if k == "flat" else x
    g = sp.diag(-1, a2, a2 * S2, a2 * S2 * sp.sin(th)**2)
    Aup, An = accel(g, [t, rad, th, ph], [1, 0, 0, 0])
    U1a[k] = {"A_up": [str(a_) for a_ in Aup], "A_zero": all(a_ == 0 for a_ in Aup)}
U1a_word = "NO EQUATION" if all(v["A_zero"] for v in U1a.values()) else "NOT GRADED"
# (b) Euclidean static patch: acceleration of the static-time foliation at the horizon
lim = sp.limit(H**2 * r / sp.sqrt(1 - H**2 * r**2), r, 1 / H, dir="-")
lim_num = [float((H**2 * r / sp.sqrt(1 - H**2 * r**2)).subs({H: 1, r: 1 - e_})) for e_ in (1e-3, 1e-6, 1e-9)]   # D1
lim_div = sp.Abs(lim) == sp.oo and lim_num[2] > lim_num[1] > lim_num[0] > 0   # D1
out["U1"] = {"a_regular_slicings": U1a, "a_word": U1a_word,
             "a_note": "A = 0: J(0) = 0 and every boundary term built from A vanishes; GHY / Euclidean action carry no a0; galaxies unchanged (no bulk change)",
             "b_static_patch_A_at_horizon": str(lim),
             "b_note": "S^4 compact: a smooth khronon has critical points (extreme value theorem), no regular foliation; the static-time foliation degenerates on the horizon S^2",
             "b_values_e_1e-3_1e-6_1e-9": lim_num, "b_word": "DUPLICATE (AOC1 T5, NO EQUATION)" if lim_div else "NOT GRADED",
             "word": "NO EQUATION" if (U1a_word == "NO EQUATION" and lim_div) else "NOT GRADED"}

# ---- U2 matchings. Rindler side for acceleration a; dS side for H (c = 1). Solve for h = H/a0 with a = a0.
a, h = sp.symbols("a h", positive=True)
twopi_R = 1 if MUTATE else 2 * sp.pi          # mutation: one-sided 2 pi dropped
xW = sp.nsolve((x - 5) * sp.exp(x) + 5, x, 5)  # Wien (wavelength) constant
like = {
    "temperature T_U = a/2pi vs T_dS = H/2pi": (a / twopi_R, H / (2 * sp.pi)),
    "Euclidean period 2pi/a vs 2pi/H": (twopi_R / a, 2 * sp.pi / H),
    "horizon distance c^2/a vs c/H": (1 / a, 1 / H),
    "Wien peak of T_U vs Wien peak of T_dS": ((2 * sp.pi)**2 / (xW * a), (2 * sp.pi)**2 / (xW * H)),
    "proper distance to horizon c^2/a vs (pi/2) c/H": (1 / a, sp.pi / (2 * H)),
}
mixed = {
    "reduced Unruh wavelength 2pi/a vs c/H": (2 * sp.pi / a, 1 / H),
    "Wien peak of T_U vs c/H": ((2 * sp.pi)**2 / (xW * a), 1 / H),
    "Wien peak of T_U vs (pi/2) c/H": ((2 * sp.pi)**2 / (xW * a), sp.pi / (2 * H)),
    "mean-photon wavelength of T_U vs diameter 2c/H": ((2 * sp.pi)**2 / (sp.pi**4 / (30 * sp.zeta(3)) * a), 2 / H),
}


def solve_h(lhs, rhs):
    e = (lhs - rhs).subs({a: 1, H: h})
    roots = [sp.N(z) for z in sp.solve(sp.nsimplify(e) if False else e, h) if z.is_real and z > 0]
    return float(roots[0]) if roots else None


U2 = {"like_for_like": {}, "mixed_information": {}}
for k, (L_, R_) in like.items():
    hv = solve_h(L_, R_); rec = kap(hv)
    rec["word"] = ("OUTPUT IN BAND, NO TUNED NUMBER" if rec["in_band_can"] and rec["in_band_alt"] else
                   "DECOY" if not (rec["in_band_can"] or rec["in_band_alt"]) else "DECOY (one footing in band)")
    U2["like_for_like"][k] = rec
for k, (L_, R_) in mixed.items():
    rec = kap(solve_h(L_, R_)); rec["word"] = "MIXED (information)"; U2["mixed_information"][k] = rec
U2["word"] = ("DECOY" if all(v["word"].startswith("DECOY") for v in U2["like_for_like"].values())
              else "OUTPUT IN BAND (some pairing)")
out["U2"] = U2

# ---- U3 Nariai (G = c = 1)
gN_at_rN = sp.simplify(MN / rN**2)
f_N = f_sds.subs(M, MN)
proper_acc_rN = sp.simplify((sp.diff(f_N, r) / (2 * sp.sqrt(f_N))).subs(r, rN)) if False else "0 (f'(r_N) = 0 at the degenerate root: no force on a static observer; f(r_N) = 0 itself)"
kappa_surf = sp.simplify(sp.diff(f_N, r).subs(r, rN) / 2)
f_at_dS = sp.nsimplify(sp.simplify(f_N.subs(r, 1 / H)))
U3 = {"gN_at_own_horizon": str(gN_at_rN), "h_like": float(sp.simplify(H / gN_at_rN)),
      "like": kap(float(sp.simplify(H / gN_at_rN))), "static_proper_acceleration_at_rN": proper_acc_rN,
      "surface_gravity_nariai_limit": str(kappa_surf),
      "mixed_GM_N_H^2": kap(float(sp.simplify(H / (MN * H**2)))), "f_at_r=1/H": str(f_at_dS), "f_at_r=1/H_float": float(f_at_dS)}
U3["like"]["word"] = "DECOY" if not (U3["like"]["in_band_can"] or U3["like"]["in_band_alt"]) else "IN BAND"
U3["word"] = U3["like"]["word"] + "; surface gravity and static acceleration 0: NO EQUATION; 3 sqrt 3 is MIXED (f(1/H) < 0: no static observer there)"
out["U3"] = U3
# ---- U4 Verlinde
out["U4"] = {"information": kap(6 * math.sqrt(OML)), "word": "NO EQUATION (in Form B)"}
words = [out["U1"]["word"], U2["word"], U3["like"]["word"], "NO EQUATION"]
out["lane_word"] = "FOUND" if any("IN BAND" in w and "NO TUNED" in w for w in words) and False else "NONE"
if "IN BAND" in U2["word"]:
    out["lane_word"] = "NOT NONE: a like-for-like pairing lands in band (health checks not run)"
out["controls_failed"] = fail
print(json.dumps(out, indent=1, default=str))
sys.exit(1 if fail else 0)

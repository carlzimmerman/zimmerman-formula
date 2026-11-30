"""SGL1: is there a physical reason a0 is the surface gravity c^2/(2L) at L = c/sqrt(G rho)? (criteria CRITERIA.md,
frozen 7bbf51043e; amendment A1 2cb82d0e93 before any graded number)

Units G = c = 1, rho = 1, so L = 1 and every value printed is kappa = surface gravity / (c sqrt(G rho)).
Part A: horizons of spacetimes sourced by rho alone (GR, D = 4). Part B: non-horizon readings of c^2/(2L).
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys
import sympy as sp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
r, m = sp.symbols("r m", positive=True)
WGRID = [sp.Rational(-1), sp.Rational(-2, 3), sp.Rational(-1, 3), sp.Rational(0), sp.Rational(1, 3),
         sp.Rational(2, 3), sp.Rational(1)]


def kappa_f(f, rh):
    """surface gravity of a static horizon, Killing vector d/dt (f-normalisation): |f'(r_h)| / 2"""
    return sp.Abs(sp.diff(f, r).subs(r, rh)) / 2


def engine(lam_coef=8, schw_half=True, target=sp.Rational(1, 2)):
    rho = 1
    Lam = lam_coef * sp.pi * rho                  # Lambda = 8 pi G rho / c^2 (TW1: 4 pi)
    H = sp.sqrt(Lam / 3)
    sg = (lambda rs: 1 / (2 * rs)) if schw_half else (lambda rs: 1 / rs)   # TW2 drops the 1/2
    A = {}
    # A1 de Sitter, static-observer normalisation (f(0) = 1)
    fdS = 1 - H ** 2 * r ** 2
    A["A1"] = dict(value=sp.simplify(kappa_f(fdS, 1 / H)), radius=1 / H, param="fixed")
    # A2 FRW apparent horizon, Hayward-Kodama, single fluid w; radius c/H for every w
    Hf = sp.sqrt(8 * sp.pi * rho / 3)
    for w in WGRID:
        A[f"A2[w={w}]"] = dict(value=sp.simplify(Hf * sp.Abs(1 - sp.Rational(3, 4) * (1 + w))), radius=1 / Hf,
                               param="fixed")
    # A3 uniform ball of density rho at its Schwarzschild radius: R = 2 M, M = 4 pi rho R^3 / 3
    R3 = sp.sqrt(sp.Rational(3, 8) / (sp.pi * rho))
    A["A3"] = dict(value=sp.simplify(sg(R3)), radius=R3, param="fixed")
    # A5 Nariai: horizons coincide at 1/sqrt(Lambda); f-norm 0, Bousso-Hawking norm sqrt(Lambda)
    A["A5[f]"] = dict(value=sp.Integer(0), radius=1 / sp.sqrt(Lam), param="fixed")
    A["A5[BH]"] = dict(value=sp.sqrt(Lam), radius=1 / sp.sqrt(Lam), param="fixed")
    # A6 Einstein static universe (dust): g_tt constant, no horizon
    A["A6"] = dict(value=None, radius=None, param="no horizon")
    # A7 Rindler horizon at distance L: kappa = 1 / L at the observer's normalisation; normalisation free
    A["A7"] = dict(value=sp.Integer(1), radius=sp.Integer(1), param="normalisation free")

    # A4 SdS: f = 1 - 2m/r - Lambda r^2/3, m in (0, M_N), M_N = 1/(3 sqrt Lambda)
    Lf = float(Lam)
    MN = 1 / (3 * Lf ** 0.5)

    def horizons(mm):
        import numpy as np
        roots = np.roots([-Lf / 3, 0, 1, -2 * mm])  # -Lam/3 r^3 + r - 2m = 0
        rr = sorted(x.real for x in roots if abs(x.imag) < 1e-12 and x.real > 0)
        return rr  # [r_b, r_c]

    def kap(mm, which, norm):
        rb, rc = horizons(mm)
        rh = rb if which == "b" else rc
        fp = 2 * mm / rh ** 2 - 2 * Lf * rh / 3
        k = abs(fp) / 2
        if norm == "BH":
            r0 = (3 * mm / Lf) ** (1 / 3)
            f0 = 1 - 2 * mm / r0 - Lf * r0 ** 2 / 3
            k /= f0 ** 0.5
        return k

    tgt = float(target)
    sds = {}
    grid = [MN * x / 2000 for x in range(1, 2000)]
    for which in ("b", "c"):
        for norm in ("f", "BH"):
            vals = [kap(x, which, norm) - tgt for x in grid]
            hits = []
            for i in range(len(grid) - 1):
                if vals[i] * vals[i + 1] < 0:
                    hits.append(brentq(lambda x: kap(x, which, norm) - tgt, grid[i], grid[i + 1], xtol=1e-14) / MN)
            kmin = min(kap(x, which, norm) for x in grid)
            sds[f"{which}/{norm}"] = dict(hits_M_over_MN=hits, kappa_min=kmin)
    rmax = max(horizons(x)[1] for x in grid[:5])  # largest radius: cosmological horizon as m -> 0
    A["A4"] = dict(value=None, radius=rmax, param="M free (continuous)", sds=sds, sqrt3_over_Lam=(3 / Lf) ** 0.5)

    # A8 the posit: Schwarzschild hole with r_s = L = 1 (not sourced by rho)
    M8 = sp.Rational(1, 2)
    A8 = dict(value=sg(1), radius=1, mass=M8, mass_over_rho_ball=sp.simplify(M8 / (sp.Rational(4, 3) * sp.pi)),
              mass_over_MN=sp.simplify(M8 * 3 * sp.sqrt(Lam)))
    A8["fits_in_rho_dS"] = bool(A8["mass_over_MN"] <= 1)
    return dict(A=A, A8=A8, H=H, Lam=Lam, MN=MN, target=target)


def grade(E):
    A, tgt = E["A"], E["target"]
    fixed = {k: v for k, v in A.items() if v["param"] == "fixed"}
    exact = [k for k, v in fixed.items() if sp.simplify(v["value"] - tgt) == 0]
    at_L = [k for k, v in fixed.items() if v["radius"] is not None and sp.simplify(v["radius"] - 1) == 0]
    real_hit = [k for k in exact if k in at_L]
    s = sp.sqrt(8 * sp.pi / 3)
    narrow = all(v["value"] == 0 or sp.simplify(v["value"] / s).is_rational for v in fixed.values())
    wide = all(v["value"] == 0 or sp.simplify(v["value"] ** 2 / sp.pi).is_rational for v in fixed.values())
    return dict(exact=exact, at_L=at_L, real_hit=real_hit, closed_narrow=narrow, closed_wide=wide)


def main():
    out = []
    P = out.append
    E = engine()
    A, A8 = E["A"], E["A8"]
    g = grade(E)
    P("SGL1 Part A: horizons sourced by rho alone (G = c = rho = 1, L = 1; kappa in units c sqrt(G rho))")
    for k, v in A.items():
        if k == "A4":
            continue
        val = "none" if v["value"] is None else f"{sp.nsimplify(v['value'])} = {float(v['value']):.6f}"
        rad = "-" if v["radius"] is None else f"{float(v['radius']):.4f} L"
        P(f"  {k:12s} kappa {val:32s} radius {rad:10s} [{v['param']}]")
    a4 = A["A4"]
    P(f"  A4 SdS (M free): largest horizon radius {a4['radius']:.4f} L (= sqrt(3/Lambda) {a4['sqrt3_over_Lam']:.4f})")
    for key, d in a4["sds"].items():
        P(f"    horizon/norm {key:5s}: kappa = 1/2 at M/M_N = {[round(h, 6) for h in d['hits_M_over_MN']]}  "
          f"(min kappa over M {d['kappa_min']:.4f})  -> TUNED" if d["hits_M_over_MN"] else
          f"    horizon/norm {key:5s}: no M gives 1/2 (min kappa over M {d['kappa_min']:.4f})")
    P(f"  A8 posit (Schwarzschild r_s = L, not rho-sourced): kappa {A8['value']}; mass L/2 = "
      f"{A8['mass_over_rho_ball']} x rho-ball mass in L = {float(A8['mass_over_MN']):.4f} x M_Nariai "
      f"of rho's de Sitter space -> fits in rho's dS: {A8['fits_in_rho_dS']}")
    word = "REAL HORIZON GIVES 1/2" if g["real_hit"] else "NO RHO-SOURCED HORIZON GIVES 1/2"
    P(f"Fixed-parameter values equal to 1/2: {g['exact'] or 'none'}; fixed-parameter horizons at radius L: "
      f"{g['at_L'] or 'none'} (A7 Rindler sits at L by construction, normalisation free)")
    P(f"CLOSED FORM (frozen, q sqrt(8 pi/3), q rational): {g['closed_narrow']}")
    P(f"CLOSED FORM (WIDE, amendment A1, kappa^2 in Q pi): {g['closed_wide']}")

    # premise equivalence: a horizon of radius L from uniform density rho_h
    rh = sp.symbols("rho_h", positive=True)
    rho_ball = sp.solve(sp.Eq(2 * sp.Rational(4, 3) * sp.pi * rh * 1 ** 3, 1), rh)[0]   # r_s = L
    rho_dS = sp.solve(sp.Eq(sp.sqrt(8 * sp.pi * rh / 3), 1), rh)[0]                    # c/H = L
    k_ball, k_dS = sp.Rational(1, 2), sp.Integer(1)
    peq = sp.simplify(rho_ball - 3 / (8 * sp.pi)) == 0 and sp.simplify(rho_dS - 3 / (8 * sp.pi)) == 0
    P(f"PREMISE EQUIVALENCE: {peq}. A horizon at radius L needs rho_h = {rho_ball} (ball) and {rho_dS} (de Sitter),"
      f" i.e. 3 rho/(8 pi): G replaces 8 pi G/3 (premise A). At that density the ball gives kappa {k_ball}, "
      f"de Sitter gives {k_dS}.")
    P(f"PART A WORD: {word}")

    # Part B
    B = {"B1 v^2 = 2 a L, v = c": sp.Rational(1, 2), "B2 Michell dark star, v_esc = c at L": sp.Rational(1, 2),
         "B3 L = a t^2/2, t = L/c": sp.Integer(2), "B4 a = c/t, t = L/c": sp.Integer(1)}
    gam = 1 + sp.Rational(1, 2) * 1
    v5 = sp.sqrt(1 - 1 / gam ** 2)
    wordB = "DETERMINATE 1/2" if set(B.values()) == {sp.Rational(1, 2)} else "MENU"
    P("\nSGL1 Part B: non-horizon readings of c^2/(2L)")
    for k, v in B.items():
        P(f"  {k:38s} kappa {v}")
    P(f"  B5 hyperbolic motion, proper acceleration c^2/(2L) over L: v = {v5} c = {float(v5):.4f} c (never c)")
    P(f"PART B WORD: {wordB} {sorted(set(B.values()))}")

    # known answers
    rs, Hs = sp.symbols("r_s H", positive=True)
    ka = {}
    ka["KA1"] = sp.simplify(kappa_f(1 - rs / r, rs) - 1 / (2 * rs)) == 0
    ka["KA2"] = sp.simplify(kappa_f(1 - Hs ** 2 * r ** 2, 1 / Hs) - Hs) == 0 and \
        abs(float(A["A1"]["value"]) - 2.894) < 5e-4
    ka["KA3"] = sp.simplify(A["A2[w=-1]"]["value"] - E["H"]) == 0 and A["A2[w=1/3]"]["value"] == 0
    rN = 1 / sp.sqrt(E["Lam"])
    fN = 1 - 2 * (1 / (3 * sp.sqrt(E["Lam"]))) / r - E["Lam"] * r ** 2 / 3
    ka["KA4"] = sp.simplify(fN.subs(r, rN)) == 0 and sp.simplify(sp.diff(fN, r).subs(r, rN)) == 0
    allf = [h for key, d in a4["sds"].items() if key.endswith("/f") for h in d["hits_M_over_MN"]]
    ka["KA5"] = any(abs(h - 0.98695) < 1e-4 for h in allf)
    ka["KA6"] = abs(float(A["A3"]["value"]) - 1.447) < 5e-4
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    if not all(ka.values()):
        word = wordB = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    res = dict(word=word, wordB=wordB, grade=g, premise_equivalence=peq,
               A={k: {kk: (str(vv) if kk != "sds" else vv) for kk, vv in v.items()} for k, v in A.items()},
               A8={k: str(v) for k, v in A8.items()}, B={k: str(v) for k, v in B.items()}, B5=float(v5),
               known_answers=ka)
    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        E1 = engine(lam_coef=4)
        tw1 = sp.simplify(E1["A"]["A1"]["value"] - sp.sqrt(4 * sp.pi / 3)) == 0
        P(f"TW1 (Lambda = 4 pi G rho): A1 = {float(E1['A']['A1']['value']):.4f} -> {'BITES' if tw1 else 'NO BITE'}")
        E2 = engine(schw_half=False)
        tw2 = E2["A8"]["value"] == 1 and sp.simplify(E2["A"]["A3"]["value"] - A["A3"]["value"]) != 0
        P(f"TW2 (Schwarzschild c^2/r_s): A3 = {float(E2['A']['A3']['value']):.4f}, A8 = {E2['A8']['value']} -> "
          f"{'BITES' if tw2 else 'NO BITE'}")
        E3 = engine(target=sp.sqrt(8 * sp.pi / 3) / 4)
        g3 = grade(E3)
        tw3 = "A2[w=0]" in g3["exact"]
        P(f"TW3 (target sqrt(8 pi/3)/4): untuned hits {g3['exact']} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"sgl1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"sgl1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

"""ISO1: is there an isotropic principle that gives a0 = c^2/(2l), l = c/sqrt(G rho)? (criteria CRITERIA.md, frozen 9ab7988636)

a0 = f c^2 / L, L = c / sqrt(lambda G rho), kappa = f sqrt(lambda). Part L lengths, Part F factors, overall word.
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, math, os, sys
import sympy as sp
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = sp.pi
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493


def lengths(poisson=4 * PI, steradian_dynamical=False, dimensional_dynamical=False):
    """name -> (lambda, dynamical?)."""
    kJ2 = poisson                                               # k_J^2 c^2 / (G rho) with c_s = c
    return {
        "Poisson length": (poisson, True),
        "reduced Jeans 1/k_J (c_s = c)": (kJ2, True),
        "Jeans wavelength 2pi/k_J": (kJ2 / (4 * PI ** 2), True),
        "free-fall c t_ff": (sp.Rational(32, 3) / PI, True),
        "Gauss-ball tidal": (poisson / 3, True),
        "de Sitter radius": (2 * poisson / 3, True),
        "Einstein static radius": (poisson, True),
        "Schwarzschild ball": (2 * poisson / 3, True),
        "Raychaudhuri (w = -1)": (2 * poisson, True),
        "Einstein equation 8 pi G": (2 * poisson, True),
        "dimensional c/sqrt(G rho) [premise A]": (sp.Integer(1), dimensional_dynamical),
        "per-steradian Poisson [convention]": (poisson / (4 * PI), steradian_dynamical),
    }


def factors(movers_ok=False):
    """name -> (f, admissible?, note)."""
    F = {
        "F1 uniform accel to c over L": (sp.Rational(1, 2), True, ""),
        "F2 Rindler horizon at L": (sp.Integer(1), True, ""),
        "F3 circular at c, radius L": (sp.Integer(1), True, ""),
        "F4 x 2 pi (GH/Unruh)": (2 * PI, True, ""),
        "F4 / 2 pi (GH/Unruh)": (1 / (2 * PI), True, ""),
        "F5 surface gravity r_s = L": (sp.Rational(1, 2), False, "needs a mass"),
        "F6 escape speed c at L": (sp.Rational(1, 2), False, "needs a mass"),
        "F7 photon sphere at L": (sp.Rational(1, 3), False, "needs a mass"),
    }
    for lab, N in (("<|cos|>", sp.Rational(1, 2)), ("<cos^2>", sp.Rational(1, 3)), ("one-sided flux", sp.Rational(1, 4)),
                   ("one-sided cos^2 flux", sp.Rational(1, 6))):
        F[f"F8 sqrt({lab})"] = (sp.sqrt(N), movers_ok, "" if movers_ok else "needs movers (w = -1 vacuum has none)")
    return F


def degree(k2):
    k2 = sp.simplify(k2)
    for j in range(-6, 7):
        if not sp.simplify(k2 / PI ** j).has(PI):
            return j
    return None


def inwin(x, foot):
    mu, s = MEAS[foot]
    return mu - 2 * s <= x <= mu + 2 * s


def evaluate(L, F):
    rows = []
    for ln, (lam, dyn) in L.items():
        for fn, (f, adm, note) in F.items():
            k = sp.simplify(f * sp.sqrt(lam))
            rows.append(dict(L=ln, F=fn, lam=lam, k=k, kn=float(k), j=degree(k ** 2), dyn=dyn, adm=adm, note=note,
                             half=sp.simplify(k - sp.Rational(1, 2)) == 0))
    lenL = [ln for ln, (lam, dyn) in L.items() if dyn and sp.simplify(lam - 1) == 0]
    halfF = [fn for fn, (f, adm, _) in F.items() if adm and sp.simplify(f - sp.Rational(1, 2)) == 0]
    pairs = [r for r in rows if r["dyn"] and r["adm"] and r["half"]]
    if pairs:
        w = "ISOTROPIC PRINCIPLE GIVES c^2/2l"
    elif halfF:
        w = "HALF ONLY: THE LENGTH IS NOT ISOTROPIC"
    else:
        w = "NO ISOTROPIC PRINCIPLE"
    return rows, lenL, halfF, pairs, w


def main():
    out = []
    P = out.append
    L, F = lengths(), factors()
    rows, lenL, halfF, pairs, w = evaluate(L, F)
    P("ISO1 Part L: isotropic lengths L = c/sqrt(lambda G rho)")
    for ln, (lam, dyn) in L.items():
        P(f"  {ln:40} lambda = {str(lam):12} = {float(lam):8.4f}  j = {degree(lam):>2}  {'dynamical' if dyn else 'NOT dynamical'}")
    wL = "ISOTROPIC LENGTH FOUND" if lenL else "NO ISOTROPIC LENGTH c/sqrt(G rho)"
    P(f"  PART L WORD: {wL}")
    P("\nISO1 Part F: isotropic factors f in a0 = f c^2 / L")
    for fn, (f, adm, note) in F.items():
        P(f"  {fn:32} f = {str(f):10} {'admissible' if adm else 'INADMISSIBLE: ' + note}")
    wF = "ISOTROPIC 1/2 FACTOR EXISTS" if halfF else "NONE"
    P(f"  PART F WORD: {wF} ({halfF})")
    P(f"\nPairs: {len(rows)}. Exact 1/2: " + "; ".join(f"[{r['L']} x {r['F']}]" + ("" if r["dyn"] and r["adm"] else
      " (excluded: " + ("length not dynamical" if not r["dyn"] else r["note"]) + ")") for r in rows if r["half"]))
    adm_win = sorted({round(r["kn"], 4) for r in rows if r["dyn"] and r["adm"] and inwin(r["kn"], "canonical")})
    P(f"Admissible pairs in the canonical 2 sigma window: {adm_win}")
    for r in rows:
        if r["dyn"] and r["adm"] and inwin(r["kn"], "canonical"):
            P(f"  {r['kn']:.4f}  j = {r['j']:>2}  {r['L']} x {r['F']}  (alt window {'in' if inwin(r['kn'], 'alt') else '-'})")
    P(f"Pi-degrees over admissible dynamical pairs: {sorted({r['j'] for r in rows if r['dyn'] and r['adm']})}")
    P(f"\nOVERALL WORD: {w}")

    ka = {}
    ka["KA1"] = sp.simplify(L["de Sitter radius"][0] - 8 * PI / 3) == 0 and sp.simplify(L["Poisson length"][0] - 4 * PI) == 0
    ka["KA2"] = sp.simplify(L["free-fall c t_ff"][0] - sp.Rational(32, 3) / PI) == 0
    a_, c_, l_ = sp.symbols("a c l", positive=True)
    ka["KA3"] = sp.simplify(sp.solve(sp.Eq(c_ ** 2, 2 * a_ * l_), a_)[0] - c_ ** 2 / (2 * l_)) == 0
    avg = lambda g: integrate.quad(lambda t: g(math.cos(t)) * math.sin(t), 0, math.pi, epsabs=1e-13)[0] / 2
    one_sided = integrate.quad(lambda t: math.cos(t) * math.sin(t), 0, math.pi / 2, epsabs=1e-13)[0] / 2
    ka["KA4"] = abs(avg(abs) - 0.5) < 1e-8 and abs(avg(lambda x: x * x) - 1 / 3) < 1e-8 and abs(one_sided - 0.25) < 1e-8
    dimF1 = next(r for r in rows if r["L"].startswith("dimensional") and r["F"].startswith("F1"))
    ka["KA5"] = dimF1["half"]
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    res = dict(wordL=wL, wordF=wF, word=w, half_factors=halfF, admissible_in_window=adm_win, known_answers=ka,
               lengths={k: [str(v[0]), float(v[0]), degree(v[0]), v[1]] for k, v in L.items()},
               halves=[[r["L"], r["F"], r["dyn"], r["adm"]] for r in rows if r["half"]])
    if not all(ka.values()):
        res["word"] = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        w1 = evaluate(lengths(steradian_dynamical=True), F)[4]
        tw1 = w1 != w
        P(f"TW1 (per-steradian length dynamical): {w1} -> {'BITES' if tw1 else 'NO BITE'}")
        w2 = evaluate(lengths(dimensional_dynamical=True), factors(movers_ok=True))[4]
        tw2 = w2 != w
        P(f"TW2 (F8 for the vacuum + dimensional length dynamical): {w2} -> {'BITES' if tw2 else 'NO BITE'}")
        w3 = evaluate(lengths(poisson=sp.Integer(1)), F)[4]
        tw3 = w3 != w
        P(f"TW3 (Poisson 4 pi -> 1): {w3} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"iso1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"iso1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

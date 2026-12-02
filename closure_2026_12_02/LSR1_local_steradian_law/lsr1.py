"""LSR1: is there a law that counts rho over one local steradian? (criteria CRITERIA.md, frozen 93abf0389b)

Rows give s^2 = lambda G rho; Theta = angle dimension (sr = Theta^2). MUTATE=1 runs twins TW1-TW3 and exits 1 when
all bite (chain6 convention). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, math, os, sys
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = math.pi
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493
F = {"1/2": 0.5, "1": 1.0, "2 pi": 2 * PI, "1/(2 pi)": 1 / (2 * PI)}


def rows(einstein=8 * PI):
    """id -> (label, lambda in sr, Theta exponent of the rate, isotropic)."""
    return {
        "D1": ("column pull per sr, (dg/dOmega)/L", 1.0, -2, True),
        "D2": ("mass per sr within L, G (dM/dOmega)/L^3", 1 / 3, -2, True),
        "D3": ("source per sr, G rho/(4 pi)", 1 / (4 * PI), -2, True),
        "D4": ("mean over directions of dg/dOmega, /L", 1.0, -2, True),
        "D5": ("unsigned sphere total of column pulls, /L", 4 * PI, 0, True),
        "D6": ("null-beam focusing (1/2) R_ab k^a k^b", einstein / 2, 0, True),
        "D7": ("per-direction tidal eigenvalue", 4 * PI / 3, 0, True),
        "D8": ("Newton two-body along one line", 1.0, 0, False),
        "D9": ("hemisphere axial pull, /L", PI, 0, False),
    }


def grade(R, t1=True, t2=True):
    g = {}
    for k, (lab, lam, th, iso) in R.items():
        p1 = iso or not t1
        p2 = th == 0 or not t2
        p3 = abs(lam - 1) < 1e-12
        g[k] = dict(lab=lab, lam=lam, theta=th, iso=iso, T1=p1, T2=p2, T3=p3)
    if any(r["T1"] and r["T2"] and r["T3"] for r in g.values()):
        w = "LOCAL STERADIAN LAW FOUND"
    elif any(r["T3"] for r in g.values()):
        w = "PER-STERADIAN DENSITY ONLY"
    else:
        w = "NO LOCAL STERADIAN LAW"
    return g, w


def inwin(x, foot):
    mu, s = MEAS[foot]
    return mu - 2 * s <= x <= mu + 2 * s


def main():
    out = []
    P = out.append
    g, w = grade(rows())
    P("LSR1 rows: s^2 = lambda G rho; Theta exponent of the rate (sr = Theta^2)")
    for k, r in g.items():
        P(f"  {k}  {r['lab']:44} lambda = {r['lam']:9.6f}  Theta^{r['theta']:+d}  T1 {'pass' if r['T1'] else 'FAIL'}"
          f"  T2 {'pass' if r['T2'] else 'FAIL'}  T3 {'pass' if r['T3'] else '-'}")
    P("\nlambda = 1 rows: " + "; ".join(f"{k} (fails {'+'.join(t for t in ('T1', 'T2') if not r[t]) or 'none'})"
                                       for k, r in g.items() if r["T3"]))
    kap = []
    P("Rows passing T1 and T2, kappa = f sqrt(lambda):")
    for k, r in g.items():
        if r["T1"] and r["T2"]:
            for fl, f in F.items():
                x = f * math.sqrt(r["lam"])
                kap.append([k, fl, x, inwin(x, "canonical"), inwin(x, "alt")])
                P(f"  {k} f = {fl:9} kappa = {x:8.4f}  can2s {'in' if kap[-1][3] else '-'}  alt2s "
                  f"{'in' if kap[-1][4] else '-'}")
    # D1 self-consistency: (dg/dOmega) x Omega0 = c^2/L  ->  G rho L^2 Omega0 = c^2  ->  L = c / sqrt(Omega0 G rho)
    sc = {f"{nm}": 1 / math.sqrt(om) for nm, om in (("1 sr (the unit)", 1.0), ("full sky 4 pi", 4 * PI),
                                                     ("1 square degree", (PI / 180) ** 2))}
    P("\nD1 self-consistent length L / (c/sqrt(G rho)) for dg/dOmega x Omega0 = c^2/L:")
    for nm, v in sc.items():
        P(f"  Omega0 = {nm:16} L = {v:10.4f} c/sqrt(G rho)")
    P("  Premise A's length appears only with Omega0 = 1 sr, i.e. the unit.")
    P(f"\nWORD: {w}")

    ka = {}
    a = 0.01
    gax = integrate.dblquad(lambda r, th: math.sin(th) * math.cos(th), 0, a, 0, 1)[0] * 2 * PI   # G=rho=1
    om = 2 * PI * (1 - math.cos(a))
    ka["KA1"] = abs(gax / om - 1) < 1e-4
    tot = integrate.dblquad(lambda th, ph: math.sin(th), 0, 2 * PI, 0, PI)[0]
    ka["KA2"] = abs(1 / tot - 1 / (4 * PI)) < 1e-12
    ka["KA3"] = abs(0.5 * 8 * PI - 4 * PI) < 1e-15
    ka["KA4"] = abs(tot - 4 * PI) < 1e-9
    ka["KA5"] = abs(4 * PI / 3 - g["D7"]["lam"]) < 1e-15
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    res = dict(word=w, known_answers=ka, rows=g, kappa=kap, d1_selfconsistent=sc, ka1_ratio=gax / om)
    if not all(ka.values()):
        res["word"] = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        w1 = grade(rows(), t2=False)[1]
        w2 = grade(rows(einstein=2.0))[1]
        w3 = grade(rows(), t1=False)[1]
        F_ = "LOCAL STERADIAN LAW FOUND"
        tw = [w1 == F_, w2 == F_, w3 == F_]
        for nm, ww, b in zip(("TW1 (drop T2)", "TW2 (Einstein coupling 2 G)", "TW3 (drop T1)"), (w1, w2, w3), tw):
            P(f"{nm}: {ww} -> {'BITES' if b else 'NO BITE'}")
        res.update(TW1=tw[0], TW2=tw[1], TW3=tw[2])
        if all(tw):
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"lsr1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"lsr1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

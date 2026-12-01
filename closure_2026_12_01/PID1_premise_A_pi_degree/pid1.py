"""PID1: can premise A (the a0 sector sees G rho) come out of GR plus rho? (criteria CRITERIA.md, frozen 393b1a7a15;
amendment A1 a9cd0e8e0c before any graded number)

Every construction gets its pi-degree: the smallest n in {1, 2, 4} and integer j with kappa^n / pi^j free of pi.
Units G = c = rho = 1, kappa = a / (c sqrt(G rho)). Curvature invariants are computed from the flat FRW metric.
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = sp.pi
WGRID = [sp.Rational(x) for x in ("-1", "-2/3", "-1/3", "0", "1/3", "2/3", "1")]


def frw_invariants():
    """Ricci scalar, Ricci^2 and Kretschmann of ds^2 = -dt^2 + a(t)^2 dx^2, in terms of H and dH/dt."""
    t, x, y, z = sp.symbols("t x y z")
    a = sp.Function("a")(t)
    X = [t, x, y, z]
    g = sp.diag(-1, a ** 2, a ** 2, a ** 2)
    gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
                             for l in range(4)) / 2) for k in range(4)] for j in range(4)] for i in range(4)]

    def Riem(i, j, k, l):  # R^i_{jkl}
        e = sp.diff(Gam[i][j][l], X[k]) - sp.diff(Gam[i][j][k], X[l])
        e += sum(Gam[i][k][m] * Gam[m][j][l] - Gam[i][l][m] * Gam[m][j][k] for m in range(4))
        return sp.simplify(e)
    Rm = [[[[Riem(i, j, k, l) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
    Ric = sp.Matrix(4, 4, lambda j, l: sp.simplify(sum(Rm[i][j][i][l] for i in range(4))))
    Rs = sp.simplify(sum(gi[j, l] * Ric[j, l] for j in range(4) for l in range(4)))
    Ric_up = gi * Ric * gi
    Ric2 = sp.simplify(sum(Ric[j, l] * Ric_up[j, l] for j in range(4) for l in range(4)))
    # Kretschmann: R_{ijkl} R^{ijkl} (diagonal metric)
    K = 0
    for i in range(4):
        for j in range(4):
            for k in range(4):
                for l in range(4):
                    low = g[i, i] * Rm[i][j][k][l]
                    up = Rm[i][j][k][l] * gi[j, j] * gi[k, k] * gi[l, l]
                    K += low * up
    K = sp.simplify(K)
    H, Hd = sp.symbols("H Hd")
    sub = {sp.diff(a, t, 2): (Hd + H ** 2) * a, sp.diff(a, t): H * a}
    out = {}
    for n, e in (("R", Rs), ("Ric2", Ric2), ("K", K)):
        out[n] = sp.simplify(sp.expand(e.subs(sub)))
    return out, H, Hd


def pi_degree(k):
    k = sp.nsimplify(k) if not isinstance(k, sp.Expr) else k
    if sp.simplify(k) == 0:
        return None
    for n in (1, 2, 4):
        v = sp.simplify(k ** n)
        for j in range(-4, 5):
            q = sp.simplify(v / PI ** j)
            if not q.has(PI):
                return (n, j)
    return ("?", "?")


def build(einstein=8 * PI, gauss=4 * PI, inv=None):
    INV, Hs, Hds = inv
    rows = []
    # L part: FRW, single fluid w, H^2 = (einstein/3) rho
    for w in WGRID:
        H2 = einstein / 3
        Hd = -sp.Rational(3, 2) * (1 + w) * H2
        sub = {Hs: sp.sqrt(H2), Hds: Hd}
        L = {
            "L1 H": sp.sqrt(H2),
            "L2 |dH/dt|^1/2": sp.sqrt(sp.Abs(Hd)),
            "L3 |R|^1/2": sp.sqrt(sp.Abs(INV["R"].subs(sub))),
            "L4 (Ric^2)^1/4": sp.Abs(INV["Ric2"].subs(sub)) ** sp.Rational(1, 4),
            "L5 K^1/4": sp.Abs(INV["K"].subs(sub)) ** sp.Rational(1, 4),
            "L6 |Raychaudhuri|^1/2": sp.sqrt(sp.Abs(einstein / 6 * (1 + 3 * w))),
            "L7 |dH/dt|/H": sp.Abs(Hd) / sp.sqrt(H2),
            "L8 Hayward": sp.sqrt(H2) * sp.Abs(1 - sp.Rational(3, 4) * (1 + w)),
        }
        for name, v in L.items():
            rows.append(dict(part="L", name=f"{name} [w={w}]", kappa=sp.simplify(v), circular=False))
    # G part: Gauss a = gauss rho V/A at length ell; regions' V/A in units of ell
    VA = {"ball": sp.Rational(1, 3), "cube": sp.Rational(1, 6), "cylinder h=2R": sp.Rational(1, 3),
          "half-ball": sp.Rational(2, 9)}
    Lam = einstein  # Lambda = 8 pi G rho / c^2
    lengths = {"Hubble c/H": 1 / sp.sqrt(einstein / 3), "de Sitter sqrt(3/Lambda)": sp.sqrt(3 / Lam),
               "Einstein static": 1 / sp.sqrt(gauss), "Jeans c_s=c": sp.sqrt(PI)}
    for ln, ell in lengths.items():
        for reg, va in VA.items():
            rows.append(dict(part="G", name=f"Gauss {reg} @ {ln}", kappa=sp.simplify(gauss * va * ell),
                             circular=False))
    rows.append(dict(part="G", name="Poisson rate sqrt(4 pi G rho)", kappa=sp.sqrt(gauss), circular=False))
    # H part: SGL1 fixed-parameter horizons (imported)
    sj = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_11_30", "SGL1_surface_gravity_at_L",
                                     "sgl1.json")))
    for k, v in sj["A"].items():
        if v["param"] == "fixed" and v["value"] not in ("None", None):
            rows.append(dict(part="H", name=f"SGL1 {k}", kappa=sp.sympify(v["value"]), circular=False))
    # C part: circular controls at ell = c / sqrt(G rho) (premise A's length)
    for reg, va in VA.items():
        rows.append(dict(part="C", name=f"Gauss {reg} @ c/sqrt(G rho)", kappa=sp.simplify(gauss * va), circular=True))
    rows.append(dict(part="C", name="C0 premise rate c sqrt(G rho)", kappa=sp.Integer(1), circular=True))
    for r_ in rows:
        r_["deg"] = pi_degree(r_["kappa"])
        r_["half"] = sp.simplify(r_["kappa"] - sp.Rational(1, 2)) == 0
    return rows


def word_of(rows, count_c0=False):
    nc = [r_ for r_ in rows if (not r_["circular"]) or (count_c0 and r_["name"].startswith("C0"))]
    j0 = [r_["name"] for r_ in nc if r_["deg"] is not None and r_["deg"][1] == 0]
    return ("PREMISE A REACHABLE" if j0 else "PREMISE A NOT REACHABLE FROM GR + RHO"), j0, nc


def main():
    out = []
    P = out.append
    inv = frw_invariants()
    INV, Hs, Hds = inv
    P("FRW invariants (computed from the metric): " + "; ".join(f"{k} = {v}" for k, v in INV.items()))
    rows = build(inv=inv)
    word, j0, nc = word_of(rows)
    for part, title in (("L", "L: local curvature"), ("G", "G: Gauss / Poisson"), ("H", "H: SGL1 horizons"),
                        ("C", "C: circular controls (premise length)")):
        P(f"\n{title}")
        for r_ in rows:
            if r_["part"] != part:
                continue
            d = r_["deg"]
            ds = "kappa = 0" if d is None else f"n={d[0]}, j={d[1]}"
            P(f"  {r_['name']:48s} kappa {str(sp.nsimplify(r_['kappa'])):28s} = {float(r_['kappa']):9.5f}  {ds}"
              f"{'   <- 1/2' if r_['half'] else ''}")
    js = sorted({r_["deg"][1] for r_ in nc if r_["deg"] is not None})
    nhalf = [r_["name"] for r_ in rows if r_["half"]]
    P(f"\nNon-circular constructions: {len(nc)}; pi-degrees j seen: {js}; exact 1/2: {nhalf or 'none'}")
    P(f"j = 0 among non-circular: {j0 or 'none'}")
    P(f"WORD: {word}")

    # section 3: outside ingredients carrying 1/pi
    N = [("N1 Green's normalisation 1/(4 pi) on the Poisson source", sp.sqrt(4 * PI / (4 * PI)),
          "cancels", "chosen (a normalisation of the a0 sector's own equation)", "X7 / K843"),
         ("N2 Gaussian units G = 1 instead of reduced 8 pi G = 1", sp.Integer(1), "cancels",
          "chosen (a convention; physical a0 cannot depend on it)", "KC1 section 1"),
         ("N3 direct portal lambda rho, lambda free", sp.Symbol("lambda"), "n/a", "free (TRADE under S6)",
          "K843, CFG911"),
         ("N4 solid-angle average flux / Omega_2 of a ball (Gauss ball at c/H, divided by 4 pi)",
          sp.simplify(4 * PI * sp.Rational(1, 3) / sp.sqrt(8 * PI / 3) / (4 * PI)), "partly", "chosen", "KC1 J"),
         ("N5 BH surface gravity c^4/(4 G M), M = rho x ball volume at c/H",
          sp.simplify(1 / (4 * sp.Rational(4, 3) * PI * (1 / sp.sqrt(8 * PI / 3)) ** 3)),
          "no", "-", "SGL1 A3 family")]
    P("\nSection 3, ingredients outside GR + rho:")
    for name, k, canc, forced, rec in N:
        d = pi_degree(k) if not k.free_symbols else "free"
        kv = f"{float(k):.4f}" if not k.free_symbols else "free"
        P(f"  {name:80s} kappa {kv:8s} deg {d}  cancels pi: {canc}; {forced}; record {rec}")

    # known answers
    ka = {}
    kL1 = [r_ for r_ in rows if r_["name"] == "L1 H [w=-1]"][0]
    ka["KA1"] = abs(float(kL1["kappa"]) - 2.894) < 5e-4 and kL1["deg"] == (2, 1)
    Lam = 8 * PI
    dS = {Hs: sp.sqrt(Lam / 3), Hds: 0}
    ka["KA2"] = sp.simplify(INV["R"].subs(dS) - 4 * Lam) == 0
    ka["KA3"] = sp.simplify(INV["K"].subs(dS) - 8 * Lam ** 2 / 3) == 0
    ell = sp.Symbol("ell", positive=True)
    ka["KA4"] = sp.simplify(4 * PI * (sp.Rational(4, 3) * PI * ell ** 3) / (4 * PI * ell ** 2)
                            - 4 * PI * sp.Rational(1, 3) * ell) == 0
    ka["KA5"] = abs(float(sp.sqrt(4 * PI) / 2) - 1.772) < 5e-4
    hA = {r_["name"]: float(r_["kappa"]) for r_ in rows if r_["part"] == "H"}
    ka["KA6"] = abs(hA["SGL1 A1"] - 2.894) < 5e-4 and abs(hA["SGL1 A3"] - 1.447) < 5e-4
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    if not all(ka.values()):
        word = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    res = dict(word=word, j_seen=js, j0=j0, exact_half=nhalf, invariants={k: str(v) for k, v in INV.items()},
               rows=[dict(part=r_["part"], name=r_["name"], kappa=str(r_["kappa"]), value=float(r_["kappa"]),
                          deg=r_["deg"], half=r_["half"], circular=r_["circular"]) for r_ in rows],
               known_answers=ka)
    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        r1 = build(einstein=8, inv=inv)
        j1 = [r_["name"] for r_ in r1 if r_["part"] == "L" and r_["deg"] is not None and r_["deg"][1] == 0]
        tw1 = bool(j1)
        P(f"TW1 (8 pi G -> 8 G): L constructions with j = 0: {len(j1)} (e.g. {j1[:2]}) -> {'BITES' if tw1 else 'NO BITE'}")
        r2 = build(gauss=4, inv=inv)
        j2 = [r_["name"] for r_ in r2 if r_["part"] == "G" and r_["deg"] is not None and r_["deg"][1] == 0]
        tw2 = bool(j2)
        P(f"TW2 (4 pi G -> G in Gauss): G constructions with j = 0: {j2} -> {'BITES' if tw2 else 'NO BITE'}")
        w3, j3, _ = word_of(rows, count_c0=True)
        tw3 = w3 == "PREMISE A REACHABLE"
        P(f"TW3 (C0 counted as non-circular): word {w3} ({j3}) -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"pid1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"pid1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

"""STR1: is there a reason to count the vacuum's source per steradian? (criteria CRITERIA.md, frozen 530d953d21)

lambda = Omega (magnitude) or pi sin^2(alpha) (axial) for a selected solid angle; kappa = f sqrt(lambda).
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, math, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = sp.pi
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493
F = {"1/2": sp.Rational(1, 2), "1": sp.Integer(1), "2 pi": 2 * PI, "1/(2 pi)": 1 / (2 * PI)}


def cap(alpha):
    return 2 * PI * (1 - sp.cos(alpha))


def selectors(sky=4 * PI):
    """id -> (label, lambda, U1 isotropic, U2 unit-independent, U3 not a posit)."""
    a5 = sp.acos(1 - 1 / (2 * PI))
    S = {
        "O1": ("full sky (Gauss)", sky, True, True, True),
        "O2m": ("hemisphere, magnitude", cap(PI / 2), False, True, True),
        "O2a": ("hemisphere, axial", PI * sp.sin(PI / 2) ** 2, False, True, True),
        "O3m": ("one-radian cap, magnitude", cap(1), False, True, True),
        "O3a": ("one-radian cap, axial", PI * sp.sin(1) ** 2, False, True, True),
        "O4m": ("disk-area cap (pi L^2), magnitude", cap(PI / 3), False, True, True),
        "O4a": ("disk-area cap, axial", PI * sp.sin(PI / 3) ** 2, False, True, True),
        "O5m": ("square-area cap (L^2), magnitude", cap(a5), False, True, False),
        "O5a": ("square-area cap, axial", PI * sp.sin(a5) ** 2, False, True, False),
        "O7": ("per steradian (the unit)", sp.Integer(1), True, False, True),
        "O8": ("per square degree (control)", (PI / 180) ** 2, True, False, True),
    }
    for N in (4, 6, 8, 12, 20):
        S[f"O6_{N}"] = (f"Platonic partition N = {N}", sky / N, False, True, True)
    return S


def degree(x):
    x = sp.simplify(x)
    for j in range(-6, 7):
        r = sp.simplify(x / PI ** j)
        if not r.has(PI) and r.is_algebraic:
            return j
    return None


def inwin(x, foot):
    mu, s = MEAS[foot]
    return mu - 2 * s <= x <= mu + 2 * s


def grade(S, u1=True, u2=True, u3=True):
    rows = []
    for k, (lab, lam, i1, i2, i3) in S.items():
        lam = sp.simplify(lam)
        fails = [t for t, ok, on in (("U1", i1, u1), ("U2", i2, u2), ("U3", i3, u3)) if on and not ok]
        for fl, f in F.items():
            kap = sp.simplify(f * sp.sqrt(lam))
            rows.append(dict(id=k, lab=lab, lam=lam, lamn=float(lam), f=fl, k=kap, kn=float(kap), fails=fails,
                             one=abs(float(lam) - 1) < 1e-12, half=abs(float(kap) - 0.5) < 1e-12))
    passing = [r for r in rows if not r["fails"]]
    if any(r["one"] and r["half"] for r in passing):
        w = "STERADIAN REASON FOUND"
    elif not any(r["one"] for r in passing):
        w = "NO STERADIAN REASON"
    else:
        w = "STERADIAN MENU"
    return rows, passing, w


def partition_one_sr(sky):
    return [N for N in range(1, 50) if abs(float(sky) / N - 1) < 1e-12]


def main():
    out = []
    P = out.append
    S = selectors()
    rows, passing, w = grade(S)
    P("STR1 selectors: lambda (solid angle in sr, or axial pi sin^2 alpha)")
    for k, (lab, lam, i1, i2, i3) in S.items():
        fails = [t for t, ok in (("U1", i1), ("U2", i2), ("U3", i3)) if not ok]
        P(f"  {k:6} {lab:36} lambda = {float(lam):10.6f}  j = {str(degree(lam)):>4}  "
          f"{'PASS' if not fails else 'fails ' + '+'.join(fails)}")
    P(f"\nDiscrete check: equal partitions with exactly 1 sr per cell: N in {partition_one_sr(4 * PI)} (needs N = 4 pi)")
    P("\nlambda = 1 rows: " + "; ".join(f"{k} {lab} (fails {'+'.join(f for f, ok in (('U1', i1), ('U2', i2), ('U3', i3)) if not ok)})"
                                         for k, (lab, lam, i1, i2, i3) in S.items() if abs(float(lam) - 1) < 1e-12))
    P("Passing rows' kappa (f in 1/2, 1, 2 pi, 1/(2 pi)):")
    for r in passing:
        P(f"  {r['id']:4} f = {r['f']:9} kappa = {r['kn']:.4f}  kappa^2 j = {degree(r['k'] ** 2)}  can2s "
          f"{'in' if inwin(r['kn'], 'canonical') else '-'}  alt2s {'in' if inwin(r['kn'], 'alt') else '-'}")
    P("Exact 1/2 anywhere (with its failed tests): " + "; ".join(f"{r['id']} x f {r['f']} ({'+'.join(r['fails'])})"
                                                           for r in rows if r["half"]))
    P(f"\nWORD: {w}")

    ka = {}
    ka["KA1"] = sp.simplify(cap(PI / 2) - 2 * PI) == 0 and sp.simplify(cap(PI) - 4 * PI) == 0
    ka["KA2"] = sp.simplify(PI * sp.sin(PI / 2) ** 2 - PI) == 0 and sp.simplify(PI * sp.sin(PI) ** 2) == 0
    ka["KA3"] = abs(float(cap(1)) - 2.888) < 1e-3
    ka["KA4"] = abs((180 / math.pi) ** 2 - 3282.8) < 0.05
    o1 = next(r for r in rows if r["id"] == "O1" and r["f"] == "1/(2 pi)")
    ka["KA5"] = abs(o1["kn"] - 0.5642) < 5e-5
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    res = dict(word=w, known_answers=ka, discrete=partition_one_sr(4 * PI),
               selectors={k: [v[0], str(v[1]), float(v[1]), degree(v[1]), v[2], v[3], v[4]] for k, v in S.items()},
               passing=[[r["id"], r["f"], r["kn"]] for r in passing],
               halves=[[r["id"], r["f"], r["fails"]] for r in rows if r["half"]])
    if not all(ka.values()):
        res["word"] = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        w1 = grade(S, u1=False, u3=False)[2]
        tw1 = w1 == "STERADIAN REASON FOUND"
        P(f"TW1 (drop U1 + U3): {w1} -> {'BITES' if tw1 else 'NO BITE'}")
        w2 = grade(S, u2=False)[2]
        tw2 = w2 != w
        P(f"TW2 (drop U2): {w2} -> {'BITES' if tw2 else 'NO BITE'}")
        p3 = partition_one_sr(sp.Integer(6))
        tw3 = p3 == [6]
        P(f"TW3 (sky of 6 sr): partitions with 1 sr per cell N in {p3} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"str1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"str1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

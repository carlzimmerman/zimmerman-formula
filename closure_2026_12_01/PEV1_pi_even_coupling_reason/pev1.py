"""PEV1: is there a non-geometric reason the a0 sector's coupling is pi-even? (criteria CRITERIA.md, frozen ce81166451)

s^2 = mu G rho, kappa = f sqrt(mu). Q0 unit convention, Q1 isotropy, Q2 pi-even families B-E graded by T1-T4.
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = sp.pi
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493
OMEGA_DE = 0.685
READ = {"V1": sp.Integer(1), "V2": sp.Rational(1, 2), "V4": 2 * PI, "V5": 1 / (2 * PI)}

# family, row, mu, flags: T1 dust-lattice, closed (T2), 4-volume (T3), principle (T4)
FAMS = [
    ("A", "ball radius l", 4 * PI / 3, dict(lat=False, closed=False, four=False, principle=True)),
    ("A", "ball diameter l", PI / 6, dict(lat=False, closed=False, four=False, principle=True)),
    ("B", "sc lattice", sp.Integer(1), dict(lat=True, closed=False, four=False, principle=True)),
    ("B", "bcc lattice", 4 * sp.sqrt(3) / 9, dict(lat=True, closed=False, four=False, principle=True)),
    ("B", "fcc/hcp lattice", sp.sqrt(2) / 2, dict(lat=True, closed=False, four=False, principle=True)),
    ("C", "cube side l (premise A)", sp.Integer(1), dict(lat=False, closed=False, four=False, principle=False)),
    ("C", "cube side 2l", sp.Integer(8), dict(lat=False, closed=False, four=False, principle=False)),
    ("D", "3-sphere, radius l", 2 * PI ** 2, dict(lat=False, closed=True, four=False, principle=True)),
    ("D", "hemi-3-sphere, radius l", PI ** 2, dict(lat=False, closed=True, four=False, principle=True)),
    ("E", "4-ball per l/c", PI ** 2 / 2, dict(lat=False, closed=False, four=True, principle=True)),
    ("E", "4-sphere per l/c", 8 * PI ** 2 / 3, dict(lat=False, closed=False, four=True, principle=True)),
]


def degree(k2):
    k2 = sp.nsimplify(sp.simplify(k2))
    for j in range(-8, 9):
        if not sp.simplify(k2 / PI ** j).has(PI):
            return j
    return None


def omega_k():
    return 3 / (8 * float(PI)) * OMEGA_DE


def rows(fams):
    out = []
    for fam, name, mu, fl in fams:
        for v, f in READ.items():
            if fl.get("only") and v not in fl["only"]:
                continue
            k = sp.simplify(f * sp.sqrt(mu))
            out.append(dict(fam=fam, name=name, V=v, mu=mu, k=k, kn=float(k), j=degree(k ** 2), fl=fl))
    return out


def grade(r, t1=True, t2_bound=0.01):
    fl = r["fl"]
    if r["fam"] == "A":
        return "isotropic (Q1)"
    if t1 and fl["lat"]:
        return "fails T1 (K744: static lattice is dust, w = 0)"
    if fl["closed"] and omega_k() > t2_bound:
        return f"fails T2 (|Omega_k| = {omega_k():.4f} > {t2_bound})"
    if fl["four"]:
        return "fails T3 (4-volume needs a posited time length)"
    if not fl["principle"]:
        return "fails T4 (no principle; premise A restated)"
    return "PASS"


def inwin(x, foot, ns=2):
    mu, s = MEAS[foot]
    return mu - ns * s <= x <= mu + ns * s


def word(rs, **kw):
    passing = [r for r in rs if r["fam"] != "A" and grade(r, **kw) == "PASS"]
    if not passing:
        return "NO PI-EVEN REASON", passing
    win = {round(r["kn"], 10) for r in passing if inwin(r["kn"], "canonical")}
    if win == {0.5}:
        return "PI-EVEN REASON FOUND", passing
    return "PI-EVEN REASON, MENU", passing


def main():
    out = []
    P = out.append
    rs = rows(FAMS)
    P(f"PEV1: {len(FAMS)} measures x {len(READ)} readings = {len(rs)} rows; kappa = f sqrt(mu), kappa^2 = alg x pi^j")

    # Q0
    P("\nQ0 unit convention: G -> u G divides every kappa^2 by u")
    q0 = {}
    for u, lab in ((4 * PI, "4 pi"), (8 * PI, "8 pi")):
        shifts = {degree(r["k"] ** 2 / u) - r["j"] for r in rs}
        q0[lab] = sorted(shifts)
        P(f"  u = {lab}: degree shift over all rows = {sorted(shifts)} -> "
          f"{'uniform: relative parity invariant, CONVENTION' if len(shifts) == 1 else 'NOT uniform'}")

    # Q1
    A = [r for r in rs if r["fam"] == "A"]
    q1 = "ISOTROPY FORCES PI-ODD" if all(r["j"] % 2 for r in A) else "ISOTROPY ALLOWS PI-EVEN"
    P(f"\nQ1 isotropy (family A, {len(A)} rows): j = {sorted({r['j'] for r in A})} -> {q1}")

    # Q2 table
    P("\nQ2 all rows:")
    P(f"  {'fam':3} {'measure':26} {'V':3} {'kappa':>9} {'j':>3} {'can2s':>5} {'alt2s':>5}  grade")
    for r in rs:
        P(f"  {r['fam']:3} {r['name']:26} {r['V']:3} {r['kn']:9.4f} {r['j']:>3} "
          f"{'in' if inwin(r['kn'], 'canonical') else '-':>5} {'in' if inwin(r['kn'], 'alt') else '-':>5}  {grade(r)}")
    halves = [f"{r['fam']} {r['name']} {r['V']}" for r in rs if sp.simplify(r["k"] - sp.Rational(1, 2)) == 0]
    P(f"\nRows giving exactly 1/2: {halves}")
    pe_win = sorted({round(r["kn"], 4) for r in rs if r["fam"] != "A" and r["j"] % 2 == 0 and inwin(r["kn"], "canonical")})
    P(f"pi-even rows (families B-E) in the canonical 2 sigma window, before T1-T4: {pe_win}")
    w, passing = word(rs)
    P(f"\nQ2 WORD: {w} (passing rows: {[r['name'] + ' ' + r['V'] for r in passing]})")
    res = dict(Q0=q0, Q1=q1, word=w, halves=halves, pi_even_in_window=pe_win, omega_k=omega_k(),
               rows=[dict(fam=r["fam"], name=r["name"], V=r["V"], kappa=r["kn"], k=str(r["k"]), j=r["j"],
                          grade=grade(r)) for r in rs])

    # known answers
    get = lambda nm, V: next(r for r in rs if r["name"] == nm and r["V"] == V)
    ka = {}
    ka["KA1"] = get("ball radius l", "V1")["j"] == 1 and sp.simplify(get("ball radius l", "V1")["mu"] - 4 * PI / 3) == 0
    ka["KA2"] = (sp.simplify(get("sc lattice", "V2")["k"] - sp.Rational(1, 2)) == 0
                 and abs(get("bcc lattice", "V2")["kn"] - 0.4387) < 5e-5 and abs(get("fcc/hcp lattice", "V2")["kn"] - 0.4204) < 5e-5)
    ka["KA3"] = sp.simplify(get("cube side l (premise A)", "V2")["k"] - sp.Rational(1, 2)) == 0
    ka["KA4"] = abs(omega_k() - 0.0818) < 5e-4
    ka["KA5"] = (degree(get("ball radius l", "V1")["k"] ** 2 / (4 * PI)) == 0
                 and degree(get("cube side l (premise A)", "V2")["k"] ** 2 / (4 * PI)) == -1)
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    if not all(ka.values()):
        res["word"] = "NOT EVALUABLE"
        P("NOT EVALUABLE")
    res["known_answers"] = ka

    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        w1, p1 = word(rs, t1=False)
        tw1 = w1 != w
        P(f"TW1 (drop T1): {w1}; passing {sorted({round(r['kn'], 4) for r in p1})} -> {'BITES' if tw1 else 'NO BITE'}")
        w2, p2 = word(rs, t2_bound=1.0)
        tw2 = w2 != w
        P(f"TW2 (|Omega_k| <= 1): {w2}; passing {sorted({round(r['kn'], 4) for r in p2})} -> {'BITES' if tw2 else 'NO BITE'}")
        planted = [("P", "planted principled cube", sp.Integer(1),
                    dict(lat=False, closed=False, four=False, principle=True, only=["V2"]))]
        w3, _ = word(rows(planted))
        tw3 = w3 == "PI-EVEN REASON FOUND"
        P(f"TW3 (planted principled mu = 1, V2 only): {w3} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"pev1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"pev1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

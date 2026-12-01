"""QLR1: can a quantum loop factor cancel GR's odd pi and give kappa = 1/2? (criteria CRITERIA.md, frozen fb5b47f421)

Part 1: the dimension matrix of (hbar, G, rho, c) and the loop suppression Pi^L.
Part 2: 3 vacuum templates x 3 counts x 4 mass-acceleration links, graded hbar-free / circular / pi-degree.
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = sp.pi
hb, G, c, rho, m, ell = sp.symbols("hbar G c rho m ell", positive=True)
PHYS = {hb, G, c, rho, m, ell}
Pi_ = hb * G ** 2 * rho / c ** 5


def pi_degree(k):
    if sp.simplify(k) == 0:
        return None
    for n in (1, 2, 4):
        v = sp.simplify(k ** n)
        for j in range(-8, 9):
            if not sp.simplify(v / PI ** j).has(PI):
                return (n, j)
    return ("?", "?")


def part1():
    # columns hbar, G, rho, c; rows M, L, T
    Mx = sp.Matrix([[1, -1, 1, 0], [2, 3, -3, 1], [-1, -2, 0, -1]])
    ns = Mx.nullspace()
    v = ns[0] / ns[0][0]
    loops = {}
    for L in (1, 2, 3):
        term = (hb * G / (c ** 3 * ell ** 2)) ** L
        at = sp.simplify(term.subs(ell, c / sp.sqrt(G * rho)))
        loops[L] = dict(ratio=sp.simplify(at / Pi_ ** L), hbar_laden=at.has(hb))
    don = sp.simplify((sp.Rational(41, 10) / PI * hb * G / (c ** 3 * ell ** 2)).subs(ell, c / sp.sqrt(G * rho)))
    return dict(nullity=len(ns), vector=list(v), loops=loops, donoghue=don)


def templates(loop_den=16 * PI ** 2, planted=False):
    T = {"V1 Coleman-Weinberg": m ** 4 * c ** 5 / (64 * PI ** 2 * hb ** 3),
         "V2 cutoff loop": m ** 4 * c ** 5 / (loop_den * hb ** 3),
         "V3 thermal (Stefan-Boltzmann)": PI ** 2 * m ** 4 * c ** 5 / (30 * hb ** 3)}
    if planted:
        T["TW3 planted"] = 4 * m ** 4 * c ** 5 / (3 * hb ** 3)
    return T


def counts(sds_hbar=True):
    R2 = 3 * c ** 2 / (8 * PI * G * rho)
    sds = PI * R2 * c ** 3 / (hb * G) if sds_hbar else PI * R2 * c ** 3 / G / (c ** 5 / (G ** 2 * rho)) * 0 + \
        PI * R2 * c ** 3 / (G * (sp.Symbol("ellP2_fixed", positive=True)))
    return {"N1 one field": (sp.Integer(1), False), "N2 S_dS(rho)": (sp.simplify(sds), False),
            "N3 S at c/sqrt(G rho)": (PI * c ** 5 / (hb * G ** 2 * rho), True)}


LINKS = {"r=1": sp.Integer(1), "r=1/2": sp.Rational(1, 2), "r=1/(2pi)": 1 / (2 * PI), "r=2pi": 2 * PI}


def part2(loop_den=16 * PI ** 2, sds_hbar=True, planted=False):
    rows = []
    for tn, u in templates(loop_den, planted).items():
        for cn, (N, circ) in counts(sds_hbar).items():
            if planted and tn != "TW3 planted":
                continue
            msol = sp.simplify(((rho * c ** 2) / (N * u / m ** 4)) ** sp.Rational(1, 4))
            for ln, r in LINKS.items():
                if planted and ln != "r=1":
                    continue
                kap = sp.simplify(r * msol * c ** 3 / hb / (c * sp.sqrt(G * rho)))
                free = kap.free_symbols
                hfree = not (free & PHYS) and not any(s.name == "ellP2_fixed" for s in free)
                d = pi_degree(kap) if hfree else None
                half = hfree and sp.simplify(kap - sp.Rational(1, 2)) == 0
                rows.append(dict(template=tn, count=cn, link=ln, kappa=kap, hbar_free=hfree, circular=circ,
                                 deg=d, half=half))
    return rows


def word2(rows):
    adm = [r_ for r_ in rows if r_["hbar_free"] and not r_["circular"]]
    if not adm:
        return "NO HBAR-FREE LOOP ROUTE", adm, []
    j0 = [r_ for r_ in adm if r_["deg"] is not None and r_["deg"][1] == 0]
    if all(r_["half"] for r_ in adm):
        return "DETERMINATE 1/2", adm, j0
    return ("MENU WITH PI-FREE VALUES" if j0 else "PI-ODD SURVIVES"), adm, j0


def main():
    out = []
    P = out.append
    p1 = part1()
    P(f"QLR1 Part 1: null space dimension {p1['nullity']}, vector (hbar, G, rho, c) = {p1['vector']} -> Pi = hbar G^2 rho / c^5")
    for L, d in p1["loops"].items():
        P(f"  L = {L}: (hbar G / c^3 ell^2)^L at ell = c/sqrt(G rho) = Pi^{L} x {d['ratio']}; hbar-laden {d['hbar_laden']}")
    P(f"  Donoghue one-loop at ell = c/sqrt(G rho): {p1['donoghue']}  (= 41/(10 pi) Pi)")
    w1 = "LOOPS DECOUPLE" if (p1["nullity"] == 1 and all(d["ratio"] == 1 and d["hbar_laden"]
                                                          for d in p1["loops"].values())) else "LOOPS ENTER"
    P(f"PART 1 WORD: {w1}  (rho_DE / rho_Planck ~ 1e-123: each loop order is that small, or kappa carries hbar)")

    rows = part2()
    w2, adm, j0 = word2(rows)
    P("\nQLR1 Part 2: 36 combinations (template x count x link)")
    for r_ in rows:
        tag = "CIRCULAR" if r_["circular"] else ""
        if r_["hbar_free"]:
            d = r_["deg"]
            P(f"  {r_['template']:30s} {r_['count']:22s} {r_['link']:10s} kappa {str(r_['kappa']):34s} = "
              f"{float(r_['kappa']):9.5f}  n={d[0]}, j={d[1]} {tag}{'  <- 1/2' if r_['half'] else ''}")
        else:
            P(f"  {r_['template']:30s} {r_['count']:22s} {r_['link']:10s} HBAR-LADEN (kappa depends on "
              f"{sorted(s.name for s in r_['kappa'].free_symbols)}) {tag}")
    js = sorted({r_["deg"][1] for r_ in adm if r_["deg"]}, key=lambda x: (str(type(x)), x))
    ns = sorted({r_["deg"] for r_ in adm if r_["deg"]})
    P(f"\nAdmissible (hbar-free, not circular): {len(adm)} of {len(rows)}; pi-degrees (n, j): {ns}")
    P(f"j = 0 admissible: {[(r_['template'], r_['link']) for r_ in j0] or 'none'}; "
      f"exact 1/2: {[(r_['template'], r_['count'], r_['link']) for r_ in rows if r_['half']] or 'none'}")
    P(f"PART 2 WORD: {w2}")

    # known answers
    ka = {}
    ka["KA1"] = p1["nullity"] == 1 and p1["vector"] == [1, 2, 1, -5]
    ka["KA2"] = sp.simplify(p1["donoghue"] - sp.Rational(41, 10) / PI * Pi_) == 0
    ka["KA3"] = sp.simplify(counts()["N2 S_dS(rho)"][0] - sp.Rational(3, 8) / Pi_) == 0
    uS = sp.symbols("u", positive=True)
    rs = sp.solve(sp.Eq(sp.Rational(4, 3) * PI * ell ** 3 * rho * c ** 2, ell * c ** 4 / (2 * G)), rho)[0]
    ka["KA4"] = sp.simplify(rs - 3 * c ** 2 / (8 * PI * G * ell ** 2)) == 0
    ka["KA5"] = all(not r_["hbar_free"] for r_ in rows if r_["count"] == "N1 one field")
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    if not all(ka.values()):
        w1 = w2 = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    res = dict(part1_word=w1, part2_word=w2, part1=dict(nullity=p1["nullity"], vector=[str(x) for x in p1["vector"]],
               donoghue=str(p1["donoghue"])),
               rows=[dict(template=r_["template"], count=r_["count"], link=r_["link"], kappa=str(r_["kappa"]),
                          value=(float(r_["kappa"]) if r_["hbar_free"] else None), hbar_free=r_["hbar_free"],
                          circular=r_["circular"], deg=r_["deg"], half=r_["half"]) for r_ in rows],
               known_answers=ka)
    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        r1 = part2(sds_hbar=False)
        tw1 = all(not r_["hbar_free"] for r_ in r1 if r_["count"] == "N2 S_dS(rho)")
        P(f"TW1 (S_dS without 1/hbar): N2 rows hbar-free: "
          f"{sum(r_['hbar_free'] for r_ in r1 if r_['count'] == 'N2 S_dS(rho)')} -> {'BITES' if tw1 else 'NO BITE'}")
        r2 = part2(loop_den=16 * PI)
        d0 = {(r_["count"], r_["link"]): r_["deg"] for r_ in rows if r_["template"] == "V2 cutoff loop" and r_["hbar_free"]}
        d2 = {(r_["count"], r_["link"]): r_["deg"] for r_ in r2 if r_["template"] == "V2 cutoff loop" and r_["hbar_free"]}
        tw2 = bool(d0) and all(d0[k] != d2.get(k) for k in d0)
        P(f"TW2 (1/(16 pi^2) -> 1/(16 pi)): V2 degrees {sorted(set(d0.values()))} -> {sorted(set(d2.values()))} -> "
          f"{'BITES' if tw2 else 'NO BITE'}")
        r3 = part2(planted=True)
        hit = [r_ for r_ in r3 if r_["count"] == "N2 S_dS(rho)"]
        tw3 = bool(hit) and hit[0]["hbar_free"] and hit[0]["deg"] is not None and hit[0]["deg"][1] == 0
        P(f"TW3 (planted template): kappa {hit[0]['kappa'] if hit else None}, degree {hit[0]['deg'] if hit else None}"
          f" -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"qlr1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"qlr1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

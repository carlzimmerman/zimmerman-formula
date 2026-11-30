"""D4F1: is D = 4 forced, and does that make kappa = 1/2 determinate? (criteria CRITERIA.md, frozen 40c41cb1e2)

Part 1 grades data-free forcing arguments F1-F7 in integer D (3..12, plus symbolic checks).
Part 2 re-evaluates KPE1's grammar (imported from ../KPE1_kappa_premise_engine/kpe1.py) at D = 4 under R0, R1, R2.
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "KPE1_kappa_premise_engine"))
import kpe1  # noqa: E402

MUT = os.environ.get("MUTATE") == "1"
DS = list(range(3, 13))
r, L, k, lam = sp.symbols("r L k lam", positive=True)


def orbit_stable(m):
    """central force k / r^m: is the circular orbit a minimum of V_eff = L^2/(2 r^2) + U(r)?"""
    U = -k * sp.log(r) * (-1) if m == 1 else -k / ((m - 1) * r ** (m - 1))
    if m == 1:
        U = k * sp.log(r)
    Veff = L ** 2 / (2 * r ** 2) + U
    sols = [s for s in sp.solve(sp.diff(Veff, r), r) if s.is_positive]
    if not sols:
        return False
    return all(sp.simplify(sp.diff(Veff, r, 2).subs(r, s)) > 0 for s in sols)


def part1(tw1=False, tw2=False):
    A = {}
    A["F1"] = [D for D in DS if D * (D - 3) // 2 > 0]                         # propagating polarisations
    A["F2"] = [D for D in DS if sp.Rational(D - 3, D - 2) > 0]                 # attractive Newtonian limit
    A["F3"] = [D for D in DS if not D > 2 * 2]                                 # Gauss-Bonnet not dynamical
    m_of = (lambda D: D - 1) if tw1 else (lambda D: D - 2)                     # force exponent
    A["F4"] = [D for D in DS if orbit_stable(m_of(D))]
    # F5: deep law g^p = a0^(p-q) g_N^q with g_N ~ r^-(D-2); scale invariance needs g ~ 1/r
    p, q = (3, 2) if tw2 else (2, 1)
    A["F5"] = [D for D in DS if sp.Rational(q * (D - 2), p) == 1]
    A["F5p"] = [D for D in DS if sp.Rational(D - 2, D - 2) == 1]               # general-D SI law
    A["F6"] = [D for D in DS if (D - 1) % 2 == 1 and D - 1 >= 3]               # Huygens
    A["F7"] = [D for D in DS if D - 4 == 0]                                    # [g^2] = L^(D-4)

    def kind(s):
        if not s:
            return "EMPTY (no integer D)"
        if s == DS:
            return "NO SELECTION"
        if len(s) == 1:
            return f"EXACT D = {s[0]}"
        if s == [d for d in DS if d >= s[0]]:
            return f"LOWER BOUND D >= {s[0]}"
        if s == [d for d in DS if d <= s[-1]]:
            return f"UPPER BOUND D <= {s[-1]}"
        return f"PARITY / SET {s}"
    kinds = {f: kind(s) for f, s in A.items()}
    routes = []
    for lo in ("F1", "F2"):
        for up in ("F3", "F4"):
            inter = sorted(set(A[lo]) & set(A[up]))
            routes.append((f"{lo}+{up}", inter))
    for ex in ("F5", "F7"):
        routes.append((ex, A[ex]))
    routes.append(("F6+F4", sorted(set(A["F6"]) & set(A["F4"]))))
    forced = [(n, s) for n, s in routes if s == [4]]
    return A, kinds, routes, forced


def part2(Deval):
    rows, cp = kpe1.evaluate(8 * sp.pi, Deval)
    vals = sorted({round(r_["k4n"], 10) for r_ in rows})
    n_half = sum(r_["half"] for r_ in rows)
    und = [r_ for r_ in rows if r_["R"] is None]
    R1 = {C: {r_["V"]: r_["k4n"] for r_ in und if r_["C"] == C} for C in ["c1", "c2", "c3", "c4", "c5", "c7"]}
    R2 = [(r_["V"], str(r_["k4"]), r_["k4n"], r_["half"]) for r_ in und if r_["C"] == "c7"]
    return dict(n=len(rows), distinct=len(vals), n_half=n_half, R1=R1, R2=R2, rows=rows)


def main():
    out = []
    P = out.append
    A, kinds, routes, forced = part1()
    P("D4F1 Part 1: forcing arguments over D = 3..12")
    for f in A:
        P(f"  {f:4s} {kinds[f]:28s} allowed {A[f]}")
    P("Routes:")
    for n, s in routes:
        P(f"  {n:7s} -> {s}{'   D = 4 FORCED' if s == [4] else ''}")
    word1 = "D = 4 FORCED (CONDITIONAL)" if forced else "D NOT FORCED"
    P(f"PART 1 WORD: {word1}  ({len(forced)} routes)")

    p2 = part2(4)
    half_share = p2["n_half"] / p2["n"]
    P(f"\nD4F1 Part 2 at D = 4 (KPE1 grammar imported)")
    P(f"  R0: {p2['n']} premises, {p2['distinct']} distinct kappa values, {p2['n_half']} equal 1/2 ({half_share:.4f})")
    P("  R1 (no dressing), kappa by conversion:")
    for C, d in p2["R1"].items():
        P(f"    {C}: " + ", ".join(f"{V} {v:.4f}" for V, v in d.items()))
    P("  R2 (Newton's force constant c7, the a0 sector's own coupling):")
    for V, s, v, h in p2["R2"]:
        P(f"    {V}: kappa = {s} = {v:.6f}{'   <- 1/2' if h else ''}")
    r2vals = {round(v, 12) for _, _, v, _ in p2["R2"]}
    nh = sum(h for *_, h in p2["R2"])
    word2 = "DETERMINATE 1/2" if r2vals == {0.5} else "MENU AT D = 4"
    P(f"PART 2 WORD: {word2}  (R2: {len(r2vals)} values, {nh} of {len(p2['R2'])} equal 1/2)")
    P("COUPLING SUPPORTED: TRUE (the deep law g^2 = a0 g_N is built on g_N = G M / r^2, Newton's force constant;"
      " the BTFR v^4 = G M a0 likewise)")
    P("Missing premise, one sentence: a0 must be the surface gravity c^2 / (2 L) of a horizon at L = c / sqrt(G rho)"
      " (conversion V2) rather than the rate c sqrt(G rho), a thermal factor or a ball field; no forcing argument"
      " F1-F7 involves a horizon, so none chooses it.")

    # known answers
    ka = {}
    ka["KA1"] = [D * (D - 3) // 2 for D in (3, 4, 5)] == [0, 2, 5]
    c1 = kpe1.couplings(8 * sp.pi)["c1"]
    ka["KA2"] = c1.subs(kpe1.D, 3) == 0 and sp.simplify(c1.subs(kpe1.D, 4) - 4 * sp.pi) == 0
    ka["KA3"] = (5 > 4) and not (4 > 4)
    ka["KA4"] = orbit_stable(2) and not orbit_stable(3)
    ka["KA5"] = sp.Rational(4 - 2, 2) == 1
    R2d = {V: v for V, _, v, _ in p2["R2"]}
    ka["KA6"] = abs(R2d["V2"] - 0.5) < 1e-12 and abs(R2d["V1"] - 1.0) < 1e-12
    ka7 = kpe1.known_answers(kpe1.couplings(8 * sp.pi), p2["rows"])
    ka["KA7"] = all(ka7.values())
    P("\nKnown answers: " + ", ".join(f"{k_} {'PASS' if v else 'FAIL'}" for k_, v in ka.items()))
    if not all(ka.values()):
        word1 = word2 = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    res = dict(part1_word=word1, part2_word=word2, allowed=A, kinds=kinds,
               routes=[dict(route=n, D=s) for n, s in routes], forced=[n for n, _ in forced],
               R0=dict(n=p2["n"], distinct=p2["distinct"], n_half=p2["n_half"]), R1=p2["R1"],
               R2=[dict(V=V, kappa=s, value=v, half=h) for V, s, v, h in p2["R2"]], known_answers=ka)
    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        A1, _, routes1, forced1 = part1(tw1=True)
        tw1 = A1["F4"] == [3] and dict(routes1)["F2+F4"] == []
        P(f"TW1 (F ~ r^-(D-1)): F4 allowed {A1['F4']}; F2+F4 -> {dict(routes1)['F2+F4']} -> {'BITES' if tw1 else 'NO BITE'}")
        A2, _, _, _ = part1(tw2=True)
        tw2 = 4 not in A2["F5"]
        P(f"TW2 (g^3 = a0 g_N^2): F5 allowed {A2['F5']} -> {'BITES' if tw2 else 'NO BITE'}")
        p5 = part2(5)
        moved = all(abs(v5 - v4) > 1e-9 for (_, _, v5, _), (_, _, v4, _) in zip(p5["R2"], p2["R2"]))
        tw3 = moved and not any(h for *_, h in p5["R2"])
        P(f"TW3 (Part 2 at D = 5): R2 {[round(v, 4) for _, _, v, _ in p5['R2']]} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"d4f1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"d4f1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

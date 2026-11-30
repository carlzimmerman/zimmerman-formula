"""KPE1 premise engine for kappa (criteria CRITERIA.md, frozen 8c97003476).

Enumerates the 2562-premise grammar built from the D-dimensional Einstein equation, evaluates kappa(D) exactly with
sympy, and lists every premise that gives kappa = 1/2 at D = 4 with the wall that stops it.
MUTATE=1 runs twins MT1 (8 pi -> 4 pi) and MT2 (evaluate at D = 5) and exits 1 when both bite as frozen.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys, itertools, re
import sympy as sp

MUT = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
D = sp.Symbol("D", positive=True)
G, c, rho = sp.symbols("G c rho", positive=True)
pi = sp.pi
half = sp.Rational(1, 2)
BAND = (0.227, 0.607)
DCHK = [5, 6, 7, 10]


def omega(Dv):  # unit (D-2)-sphere area
    return 2 * pi ** ((Dv - 1) / sp.Integer(2)) / sp.gamma((Dv - 1) / sp.Integer(2))


def couplings(E):
    """E = Einstein's 8 pi (4 pi in twin MT1)."""
    return {
        "c0": sp.Integer(1),
        "c1": E * (D - 3) / (D - 2),
        "c2": 2 * E / ((D - 1) * (D - 2)),
        "c3": E * (D - 3) / ((D - 1) * (D - 2)),
        "c4": E,
        "c5": 2 * E * D / (D - 2),
        "c7": E * (D - 3) / ((D - 2) * omega(D)),
    }


FIELD = ["c1", "c2", "c3", "c4", "c5", "c7"]
CONV = ["V1", "V2", "V4", "V5", "V6", "V7"]


def conv_factor(V, C, cp):
    s = sp.sqrt(C)
    return {"V1": s, "V2": (D - 3) / 2 * s, "V4": 2 * pi * s, "V5": s / (2 * pi),
            "V6": cp["c1"] / ((D - 1) * s), "V7": 2 * cp["c1"] / ((D - 1) * s)}[V]


def dressings():
    out = [None]
    for i, j in itertools.permutations(FIELD, 2):
        for p in (half, sp.Integer(1)):
            out.append((i, j, p))
    return out


def grammar(E):
    cp = couplings(E)
    rows = []
    for C in ["c0"] + FIELD:
        for V in CONV:
            for R in dressings():
                k = conv_factor(V, cp[C], cp)
                if R is not None:
                    k = k * (cp[R[0]] / cp[R[1]]) ** R[2]
                rows.append(dict(C=C, V=V, R=R, k=k))
    return rows, cp


def is_eq(expr, target):
    """exact equality: numeric prefilter then sympy."""
    v = complex(sp.N(expr, 30))
    if abs(v.imag) > 1e-20 or abs(v.real - float(target)) > 1e-12:
        return False
    return sp.simplify(expr - target) == 0


def pi_weight(e):
    """exponent of pi in e**2 when e**2 = rational * pi**k, else None."""
    e2 = sp.simplify(sp.powsimp(sp.expand(e ** 2), force=True))
    k = sp.Symbol("k")
    for kk in range(-6, 7):
        q = sp.simplify(e2 / pi ** kk)
        if q.is_rational:
            return kk
    return None


def evaluate(E, Deval):
    rows, cp = grammar(E)
    for r in rows:
        k4 = sp.simplify(r["k"].subs(D, Deval))
        r["k4"] = k4
        r["k4n"] = float(sp.N(k4, 20))
        r["half"] = is_eq(k4, half)
        if r["half"]:
            vals = [float(sp.N(r["k"].subs(D, d), 20)) for d in DCHK]
            numconst = all(abs(v - 0.5) < 1e-12 for v in vals)
            r["dconst"] = numconst and sp.simplify(r["k"] - half) == 0
            r["k_at"] = dict(zip(DCHK, vals))
            r["k_sym"] = str(sp.simplify(r["k"]))
        r["band"] = BAND[0] <= r["k4n"] <= BAND[1]
        r["posit_a"] = r["C"] == "c0"
        r["force"] = r["C"] == "c7" or (r["R"] is not None and "c7" in r["R"][:2])
        r["ratio"] = r["R"] is not None
    return rows, cp


def word(r):
    if not r["half"]:
        return "CONSISTENT" if r["band"] else "MISS"
    if r["posit_a"]:
        return "POSIT"
    if not r["dconst"]:
        return "D-TUNED"
    if r["ratio"]:
        return "PORTAL POSIT"
    if r["force"]:
        return "FORCE-LAW 1/2"
    return "EXACT CANDIDATE (UNPROMOTED)"


def label(r):
    R = "none" if r["R"] is None else f"({r['R'][0]}/{r['R'][1]})^{r['R'][2]}"
    return f"{r['C']}.{r['V']}.{R}"


def known_answers(cp, rows):
    ka = {}
    s4 = lambda e: sp.simplify(e.subs(D, 4))
    ka["KA1"] = all(sp.simplify(s4(cp[k]) - v) == 0 for k, v in
                    [("c1", 4 * pi), ("c2", 8 * pi / 3), ("c3", 4 * pi / 3), ("c5", 32 * pi), ("c7", 1)])
    ka["KA2"] = sp.simplify(omega(4) - 4 * pi) == 0 and sp.simplify(omega(5) - 2 * pi ** 2) == 0
    ka["KA3"] = sp.simplify(((D - 3) / 2).subs(D, 4) - half) == 0
    find = lambda C, V: next(r for r in rows if r["C"] == C and r["V"] == V and r["R"] is None)
    ka["KA4"] = abs(find("c2", "V5")["k4n"] - 0.460659) < 5e-7
    ka["KA5"] = abs(find("c2", "V1")["k4n"] - 2.894) < 5e-4
    ka["KA6"] = find("c0", "V2")["half"]
    src = open(os.path.abspath(__file__)).read()
    forbidden = ["9.36" + "03e-11", "1.13" + "12e-10", "5.78" + "88", "0.17" + "27", "0.4" + "17", "0.4" + "65",
                 "0.5" + "51"]
    ka["KA7"] = not any(t in src for t in forbidden)
    ka["KA8"] = all(not (r["k"].free_symbols & {G, c, rho}) for r in rows)
    return ka


def summarise(rows, cp, tag):
    out = []
    P = lambda s: out.append(s)
    P(f"KPE1 premise engine{tag}: {len(rows)} premises")
    words = {}
    for r in rows:
        r["word"] = word(r)
        words[r["word"]] = words.get(r["word"], 0) + 1
    for w, n in sorted(words.items()):
        P(f"  {w:32s} {n}")
    halfs = [r for r in rows if r["half"]]
    P(f"\nPremises giving kappa = 1/2 exactly at the evaluation dimension: {len(halfs)}")
    for r in sorted(halfs, key=lambda r: (r["R"] is not None, r["C"], r["V"])):
        ks = ", ".join(f"D{d}={v:.4f}" for d, v in r["k_at"].items())
        P(f"  {label(r):26s} {r['word']:30s} kappa(D) = {r['k_sym']}   [{ks}]")
    nb = sum(r["band"] for r in rows)
    P(f"\nIn band [{BAND[0]}, {BAND[1]}]: {nb}/{len(rows)} = {nb/len(rows):.3f}")
    return out, words, halfs


def decoys(rows):
    targets = [sp.Rational(1, 4), sp.Rational(1, 3), half, sp.Rational(2, 3), sp.Rational(3, 4), sp.Integer(1),
               sp.Rational(3, 2), sp.Integer(2)]
    res = {}
    for t in targets:
        res[str(t)] = sum(1 for r in rows if is_eq(r["k4"], t))
    return res


def secondary(cp):
    c7 = cp["c7"]
    s1 = sp.simplify(c7.subs(D, 4) - 1) == 0 and all(sp.simplify(c7.subs(D, d) - 1) != 0 for d in DCHK)
    c7v = {d: str(sp.simplify(c7.subs(D, d))) for d in [4] + DCHK}
    bad = []
    for i, j in itertools.permutations(FIELD, 2):
        for p in (half, sp.Integer(1)):
            e = sp.simplify((cp[i] / cp[j]) ** p)
            for t in (half, sp.Rational(1, 4)):
                if sp.simplify(e - t) == 0:
                    bad.append((i, j, str(p), str(t)))
    return s1, c7v, len(bad) == 0, bad


def main():
    E0 = 8 * pi
    rows, cp = evaluate(E0, 4)
    ka = known_answers(cp, rows)
    lines, words, halfs = summarise(rows, cp, "")
    lines.append("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    dec = decoys(rows)
    rank = sorted(dec.values(), reverse=True).index(dec["1/2"]) + 1
    lines.append(f"\nDecoy guard (exact hits at D = 4): {dec}; rank of 1/2: {rank} of {len(dec)}")
    rows5, _ = evaluate(E0, 5)
    n5 = sum(r["half"] for r in rows5)
    lines.append(f"Base rate: exact 1/2 hits with every premise evaluated at D = 5: {n5}")
    s1, c7v, s2, bad = secondary(cp)
    lines.append(f"\nPREMISE A IS D = 4 SPECIFIC: {'TRUE' if s1 else 'FALSE'}  (c7(D): {c7v})")
    lines.append(f"NO D-CONSTANT PI-FREE RATIO: {'TRUE' if s2 else 'FALSE'}  {bad if bad else ''}")
    cand = [r for r in rows if r["word"] == "EXACT CANDIDATE (UNPROMOTED)"]
    ok = all(ka.values())
    if not ok:
        lane = "NOT EVALUABLE"
    elif cand:
        lane = "EXACT CANDIDATE FOUND"
    else:
        lane = "CLOSURE OVER THE GRAMMAR"
    minimal = sorted([r for r in halfs if r["R"] is None], key=lambda r: (r["C"], r["V"]))
    lines.append(f"\nLANE WORD: {lane}")
    lines.append("Minimal premises giving 1/2 (no dressing), with their wall:")
    for r in minimal:
        lines.append(f"  {label(r):18s} {r['word']}")
    exit_code = 0
    res = dict(lane=lane, known_answers=ka, words=words, decoys=dec, half_rank=rank, d5_half_hits=n5,
               premise_a_d4_specific=s1, c7_values=c7v, no_dconst_ratio=s2,
               half_premises=[dict(p=label(r), word=r["word"], k_sym=r["k_sym"], k_at={str(k): v for k, v in r["k_at"].items()})
                              for r in halfs],
               candidates=[label(r) for r in cand], n=len(rows),
               band_fraction=sum(r["band"] for r in rows) / len(rows))

    if MUT:
        lines.append("\n=== MUTATE twins ===")
        # MT1: 8 pi -> 4 pi
        rm, cpm = evaluate(4 * pi, 4)
        base = {label(r): r["k4n"] for r in rows}
        ok_move = True
        for r in rm:
            b = base[label(r)]
            ratio = r["k4n"] / b
            if r["R"] is not None and r["C"] == "c0" and r["V"] in ("V1", "V2", "V4", "V5"):
                exp = 1.0
            elif r["R"] is not None:
                continue  # dressed field premises: only the bare factor moves; not graded beyond pure ratios
            elif r["C"] == "c0":
                exp = 1.0 if r["V"] in ("V1", "V2", "V4", "V5") else 0.5
            else:
                exp = 2 ** -0.5
            if abs(ratio - exp) > 1e-9:
                ok_move = False
        kam = known_answers(cpm, rm)
        mt1 = ok_move and kam["KA6"] and not kam["KA4"]
        lines.append(f"MT1 (8 pi -> 4 pi): moves as frozen {ok_move}; KA6 still {kam['KA6']}; KA4 fails {not kam['KA4']}"
                     f" -> {'BITES' if mt1 else 'DOES NOT BITE'}")
        # MT2: evaluate at D = 5
        tuned = {label(r) for r in rows if r["half"] and not r["dconst"]}
        const = {label(r) for r in rows if r["half"] and r["dconst"]}
        h5 = {label(r) for r in rows5 if r["half"]}
        mt2 = not (tuned & h5) and const <= h5 and len(tuned) > 0
        lines.append(f"MT2 (D = 5): D-tuned leaving {len(tuned - h5)}/{len(tuned)}; D-constant staying "
                     f"{len(const & h5)}/{len(const)} -> {'BITES' if mt2 else 'DOES NOT BITE'}")
        res["MT1_bites"], res["MT2_bites"] = mt1, mt2
        if mt1 and mt2:
            exit_code = 1
            lines.append("Both twins bite as frozen: exit 1 (chain6 convention).")
        else:
            lines.append("A twin did not bite: engine hard-coded, lane VOID.")
    sfx = "_MUTATE" if MUT else ""
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, f"kpe1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"kpe1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(exit_code)


if __name__ == "__main__":
    main()

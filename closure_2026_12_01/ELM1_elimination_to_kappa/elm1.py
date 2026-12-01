"""ELM1: does process of elimination leave kappa = 1/2 alone? (criteria CRITERIA.md, frozen e683f9fb99)

Candidate space: KPE1's grammar at D = 4 (imported unchanged). Eliminators X1 D = 4, X2 one coupling, X3 pi-parity,
X4A Newton's constant (premise A), X4N Poisson, W measured window per footing. Stacks S0, SP, SA, SN, SF.
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_11_30", "KPE1_kappa_premise_engine"))
import kpe1  # noqa: E402

MUT = os.environ.get("MUTATE") == "1"
PI = sp.pi
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493


def window(foot, nsig, planted=None):
    if planted:
        return planted
    mu, s = MEAS[foot]
    return (mu - nsig * s, mu + nsig * s)


def parity(k):
    """'odd' if kappa^2 = algebraic x pi^odd, 'even' if pi^even (incl. pi^0), else None (j via kpe1-style search)."""
    v = sp.simplify(k ** 2)
    for j in range(-6, 7):
        if not sp.simplify(v / PI ** j).has(PI):
            return "odd" if j % 2 else "even"
    return None


def rows_at(E=8 * PI):
    rows, cp = kpe1.evaluate(E, 4)
    for r in rows:
        r["parity"] = parity(r["k4"])
        r["lab"] = kpe1.label(r)
    return rows, cp


def stack(rows, name, win, parity_on=True):
    lo, hi = win
    sel = []
    for r in rows:
        if name in ("SP", "SA", "SN", "SF") and r["R"] is not None:      # X2
            continue
        if name in ("SP", "SF") and parity_on and r["parity"] != "odd":  # X3
            continue
        if name == "SA" and r["C"] not in ("c0", "c7"):                  # X4A
            continue
        if name == "SN" and r["C"] != "c1":                              # X4N
            continue
        if name != "SF" and not (lo <= r["k4n"] <= hi):                  # W
            continue
        sel.append(r)
    vals = {}
    for r in sel:
        vals.setdefault(round(r["k4n"], 10), []).append(r["lab"])
    return vals


def fmt(vals, foot=None):
    out = []
    for v, labs in sorted(vals.items()):
        pulls = " ".join(f"{f[:3]} {(v - MEAS[f][0]) / MEAS[f][1]:+.2f}s" for f in MEAS)
        out.append(f"{v:.6f} [{', '.join(sorted(set(labs))[:3])}{' ...' if len(set(labs)) > 3 else ''}] ({pulls})")
    return out


def word(SF, SP):
    half = 0.5
    if set(SF) == {half}:
        return "1/2 DERIVED BY ELIMINATION"
    sp_both = [SP[("canonical", 2)], SP[("alt", 2)]]
    if all(set(s) == {half} for s in sp_both):
        return "1/2 SELECTED BY ELIMINATION"
    if any(half in s for s in sp_both):
        return "SHORT LIST WITH 1/2"
    return "1/2 ELIMINATED ON PROVEN PREMISES"


def main():
    out = []
    P = out.append
    rows, cp = rows_at()
    P(f"ELM1: candidate space KPE1 grammar at D = 4: {len(rows)} premises, "
      f"{len({round(r['k4n'], 10) for r in rows})} distinct kappa")
    SF = stack(rows, "SF", (0, 1e9))
    P(f"\nSF (data-free proven: D = 4, one coupling, pi-parity): {len(SF)} values")
    P("  " + ", ".join(f"{v:.4f}" for v in sorted(SF)))
    P(f"  1/2 in SF: {0.5 in SF}")
    res = dict(SF=sorted(SF))
    SPd = {}
    for foot in MEAS:
        for ns in (1, 2, 3):
            w = window(foot, ns)
            P(f"\n=== footing {foot}, {ns} sigma window [{w[0]:.3f}, {w[1]:.3f}] ===")
            S0 = stack(rows, "S0", w)
            P(f"  S0 data only (full grammar): {len(S0)} distinct values survive")
            for nm, title in (("SP", "SP proven (D=4, one coupling, parity)"), ("SA", "SA premise A (Newton's constant)"),
                              ("SN", "SN Poisson (density -> Newtonian field)")):
                s = stack(rows, nm, w)
                if nm == "SP":
                    SPd[(foot, ns)] = s
                P(f"  {title}: {len(s)} -> " + ("; ".join(fmt(s)) if s else "none"))
                res[f"{nm}_{foot}_{ns}"] = sorted(s)
            res[f"S0_{foot}_{ns}"] = len(S0)
    w = word(SF, SPd)
    sep = ("The premise that separates SP from SA is the coupling's pi-parity: Newton's constant (c0 / c7) gives pi-even "
           "kappa (1/2 among them); every GR field-equation coupling gives pi-odd kappa (PID1, QLR1).")
    P(f"\nWORD: {w}")
    P(sep)
    P("Separating 1/2 from the nearest SP survivor at 3 sigma needs sigma(a0)/a0 <= ~2.8 % (record k03, 1/2 vs 0.461); "
      "the record's current primary measurement is 25 % in kappa (CFG493).")

    # known answers
    ka = {}
    want = {"c0": 1, "c7": 1, "c1": 4 * PI, "c2": 8 * PI / 3, "c3": 4 * PI / 3, "c4": 8 * PI, "c5": 32 * PI}
    ka["KA1"] = all(sp.simplify(cp[k].subs(kpe1.D, 4) - v) == 0 for k, v in want.items())
    find = lambda C, V: next(r for r in rows if r["C"] == C and r["V"] == V and r["R"] is None)
    ka["KA2"] = abs(find("c2", "V5")["k4n"] - 0.460659) < 5e-7
    ka["KA3"] = sp.simplify(find("c7", "V2")["k4"] - sp.Rational(1, 2)) == 0
    ka["KA4"] = find("c1", "V1")["parity"] == "odd" and find("c7", "V2")["parity"] == "even"
    wc = window("canonical", 2)
    ka["KA5"] = abs(wc[0] - 0.227) < 1e-9 and abs(wc[1] - 0.607) < 1e-9
    ka["KA6"] = all(kpe1.known_answers(cp, rows).values())
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    if not all(ka.values()):
        w = "NOT EVALUABLE"
        P("NOT EVALUABLE")
    res.update(word=w, known_answers=ka)
    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        s1 = stack(rows, "SP", window("canonical", 2), parity_on=False)
        tw1 = 0.5 in s1
        P(f"TW1 (SP without parity): survivors {sorted(round(v, 4) for v in s1)} -> {'BITES' if tw1 else 'NO BITE'}")
        rows2, _ = rows_at(E=4 * PI)
        s2 = stack(rows2, "SP", window("canonical", 2))
        tw2 = set(s2) != set(SPd[("canonical", 2)])
        P(f"TW2 (8 pi -> 4 pi): SP {sorted(round(v, 4) for v in s2)} -> {'BITES' if tw2 else 'NO BITE'}")
        pw = (0.495, 0.505)
        sa3, sp3 = stack(rows, "SA", pw), stack(rows, "SP", pw)
        tw3 = set(sa3) == {0.5} and not sp3
        P(f"TW3 (window 0.5 +- 0.005): SA {sorted(sa3)}, SP {sorted(sp3)} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"elm1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"elm1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()

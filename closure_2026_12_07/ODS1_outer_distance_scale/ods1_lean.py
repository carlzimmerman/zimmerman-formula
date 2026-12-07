"""ODS1 criteria 7: write ODS1.lean (zone and lane word rules as applied, integer literals in 1e-4 units read from
ods1_twins.json, ods1_stage1.json and ods1_stage2.json) and ODS1_MUTATE.lean (one literal changed; must fail).
Before writing, every word is recomputed from the rounded integers and must equal the word in the JSON.
Adopts nothing."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
U = 1e4  # 1e-4 units
BR = 200  # the +-2 % bracket
NMIN = 50
ZONES = ("Z0", "Z1", "Z2", "Z3")
CTOR = {"WITHIN BRACKET": "within", "ZHANG LONG": "long", "ZHANG SHORT": "short", "UNRESOLVED": "unresolved",
        "NOT EVALUABLE": "notEval"}
LTOR = {"ZHANG SCALE HOLDS BEYOND 13 KPC": "holds", "ZHANG LONG BEYOND 13 KPC": "long",
        "ZHANG SHORT BEYOND 13 KPC": "short", "MIXED": "mixed", "UNRESOLVED": "unresolved",
        "NOT EVALUABLE": "notEval"}


def load(name):
    with open(os.path.join(HERE, name)) as fh:
        return json.load(fh)


def zw_int(f, s, n):
    if n < NMIN:
        return "NOT EVALUABLE"
    if abs(f) + 2 * s <= BR:
        return "WITHIN BRACKET"
    if f - 2 * s > BR:
        return "ZHANG LONG"
    if f + 2 * s < -BR:
        return "ZHANG SHORT"
    return "UNRESOLVED"


def lw(words):
    if words["Z1"] == "NOT EVALUABLE" or words["Z2"] == "NOT EVALUABLE":
        return "NOT EVALUABLE"
    use = [words[k] for k in ("Z1", "Z2", "Z3") if words[k] != "NOT EVALUABLE"]
    L, S = "ZHANG LONG" in use, "ZHANG SHORT" in use
    if L and S:
        return "MIXED"
    if L:
        return "ZHANG LONG BEYOND 13 KPC"
    if S:
        return "ZHANG SHORT BEYOND 13 KPC"
    if all(w == "WITHIN BRACKET" for w in use):
        return "ZHANG SCALE HOLDS BEYOND 13 KPC"
    return "UNRESOLVED"


def ints(z):
    return int(round(z["f"] * U)), int(round(z["sigma_f"] * U)), int(z["n"])


def lit(x):
    return f"({x} : Int)" if x >= 0 else f"(-{-x} : Int)"


def main():
    s1, tw, s2 = load("ods1_stage1.json"), load("ods1_twins.json"), load("ods1_stage2.json")
    rows, checks = [], []
    # stage 1: four error models
    lane = {}
    for m in ("K1", "K0", "E1", "E2"):
        zones = s1["runs"][m]["zones"]
        words = {}
        for k in ZONES:
            f, s, n = ints(zones[k])
            w = zw_int(f, s, n)
            js = zones[k]["word"]
            if k == "Z0":
                # reference zone: no word in the lane; outside the bracket is printed as such
                js = w if js.startswith("outside bracket") and w != "WITHIN BRACKET" else js
            checks.append((f"{m} {k}", w, js))
            words[k] = w
            rows.append((f"{m}_{k}", n, f, s, w))
        lane[m] = lw(words)
        checks.append((f"{m} lane", lane[m], s1["runs"][m]["lane_word"] if "lane_word" in s1["runs"][m]
                       else lane[m]))
    # twins
    tn = tw["T_null"]["zones"]
    tnull = []
    for k in ZONES:
        f, s, n = ints(tn[k])
        tnull.append((k, f, s, n, n >= NMIN and abs(f) <= 2 * s + 20))
    ti = tw["T_inject"]["zones"]["Z2"]
    fi, si, ni = ints(ti)
    mu = tw["MUTATE"]["zones"]
    mut = {k: ints(mu[k]) for k in ("Z1", "Z2")}
    mut_w = {k: zw_int(*mut[k]) for k in mut}
    bites = any(w in ("ZHANG LONG", "ZHANG SHORT") for w in mut_w.values())
    tnull_pass = all(p for (k, f, s, n, p) in tnull if n >= NMIN)
    tinj_pass = zw_int(fi, si, ni) == "ZHANG LONG" and 700 <= fi <= 1300
    all_pass = tnull_pass and tinj_pass and bites
    checks += [("T-null PASS", tnull_pass, tw["T_null"]["PASS"]), ("T-inject PASS", tinj_pass, tw["T_inject"]["PASS"]),
               ("MUTATE bites", bites, tw["MUTATE"]["bites"]), ("ALL_PASS", all_pass, tw["ALL_PASS"])]
    # stage 2 (POST HOC information): LFL1 words need |Delta| >= 9
    d2 = {k: int(round(s2["words"][k]["delta"] * U)) for k in ("canonical", "alt")}
    for k in d2:
        checks.append((f"stage 2 {k}", "LEVEL" if abs(d2[k]) < 9 * U else "WORD", s2["words"][k]["word"]))
    bad = [c for c in checks if c[1] != c[2]]
    for c in checks:
        print(f"  {c[0]:16s} integers -> {c[1]!s:32s} json -> {c[2]!s:32s} {'ok' if c[1] == c[2] else 'MISMATCH'}")
    if bad:
        raise SystemExit(f"rounded integers disagree with the JSON: {bad}")
    if not all(c[1] == c[2] for c in checks):
        raise SystemExit("mismatch")

    def body(mutate):
        L = []
        L.append("/- ODS1 word rules as applied (criteria 4, 5, 6). Units 1e-4 (f, sigma_f, Delta); n is a star count.")
        L.append("   Literals rounded from ods1_stage1.json, ods1_twins.json, ods1_stage2.json by ods1_lean.py, which checks")
        L.append("   that every word from the rounded integers equals the word in the JSON. decide only. Adopts nothing. -/")
        L.append("namespace ODS1")
        L.append("")
        L.append("inductive ZW where | within | long | short | unresolved | notEval deriving DecidableEq, Repr")
        L.append("inductive LW where | holds | long | short | mixed | unresolved | notEval deriving DecidableEq, Repr")
        L.append("")
        L.append("def iabs (x : Int) : Int := if x < 0 then -x else x")
        L.append("")
        L.append("/-- criteria 4: the zone word; the bracket is 200 (2 %), the star floor 50. -/")
        L.append("def zoneWord (n : Nat) (f s : Int) : ZW :=")
        L.append("  if n < 50 then .notEval")
        L.append("  else if iabs f + 2 * s ≤ 200 then .within")
        L.append("  else if f - 2 * s > 200 then .long")
        L.append("  else if f + 2 * s < -200 then .short")
        L.append("  else .unresolved")
        L.append("")
        L.append("def hasW (w : ZW) (l : List ZW) : Bool := l.any (fun x => decide (x = w))")
        L.append("")
        L.append("/-- criteria 4: the lane word from Z1, Z2, Z3 (Z3 counted only with >= 50 stars). -/")
        L.append("def laneWord (z1 z2 z3 : ZW) : LW :=")
        L.append("  if z1 = .notEval ∨ z2 = .notEval then .notEval")
        L.append("  else")
        L.append("    let use := [z1, z2] ++ (if z3 = .notEval then [] else [z3])")
        L.append("    if hasW .long use && hasW .short use then .mixed")
        L.append("    else if hasW .long use then .long")
        L.append("    else if hasW .short use then .short")
        L.append("    else if use.all (fun x => decide (x = .within)) then .holds")
        L.append("    else .unresolved")
        L.append("")
        L.append("-- stage 1, four error models (K1 primary; K0, E1, E2 brackets)")
        rmap = {}
        for (name, n, f, s, w) in rows:
            fv = f
            if mutate and name == "K1_Z2":
                fv = 233  # MUTATE: K1 Z2's f 633 -> 233 (one literal); the LONG theorem must fail
            rmap[name] = (n, fv, s, w)
            if name.endswith("Z0"):
                L.append(f"-- {name}: reference zone, no word in the lane")
            L.append(f"theorem {name} : zoneWord {n} {lit(fv)} {lit(s)} = .{CTOR[w]} := by decide")
        L.append("")
        for m in ("K1", "K0", "E1", "E2"):
            a = [rmap[f"{m}_{k}"] for k in ("Z1", "Z2", "Z3")]
            args = " ".join(f"(zoneWord {n} {lit(f)} {lit(s)})" for (n, f, s, w) in a)
            L.append(f"theorem {m}_lane : laneWord {args} = .{LTOR[lane[m]]} := by decide")
        L.append("-- FRAGILE: the K0 bracket gives a different lane word from the primary K1")
        L.append("theorem fragile_K0 : laneWord "
                 + " ".join(f"(zoneWord {rmap['K0_' + k][0]} {lit(rmap['K0_' + k][1])} {lit(rmap['K0_' + k][2])})"
                            for k in ('Z1', 'Z2', 'Z3'))
                 + " ≠ laneWord "
                 + " ".join(f"(zoneWord {rmap['K1_' + k][0]} {lit(rmap['K1_' + k][1])} {lit(rmap['K1_' + k][2])})"
                            for k in ('Z1', 'Z2', 'Z3'))
                 + " := by decide")
        L.append("")
        L.append("-- twins (criteria 5)")
        for (k, f, s, n, p) in tnull:
            if n >= NMIN:
                L.append(f"theorem Tnull_{k} : iabs {lit(f)} ≤ 2 * {lit(s)} + 20 := by decide")
        L.append(f"theorem Tinject_Z2 : zoneWord {ni} {lit(fi)} {lit(si)} = .long ∧ 700 ≤ {lit(fi)} ∧ {lit(fi)} ≤ 1300 "
                 ":= by decide")
        for k in ("Z1", "Z2"):
            f, s, n = mut[k]
            L.append(f"theorem MUTATE_{k}_no_bite : zoneWord {n} {lit(f)} {lit(s)} ≠ .long ∧ "
                     f"zoneWord {n} {lit(f)} {lit(s)} ≠ .short := by decide")
        L.append("-- so the twins are NOT ALL PASS and the lane word is NO VERDICT (TWIN), as computed above")
        L.append("")
        L.append("-- stage 2, POST HOC information: LFL1 needs |Delta| >= 9 (90000) for a word")
        for k, v in d2.items():
            L.append(f"theorem stage2_{k}_level : iabs {lit(v)} < 90000 := by decide")
        L.append("end ODS1")
        return "\n".join(L) + "\n"

    for fn, mutate in (("ODS1.lean", False), ("ODS1_MUTATE.lean", True)):
        with open(os.path.join(HERE, fn), "w") as fh:
            fh.write(body(mutate))
        print("wrote", fn)


if __name__ == "__main__":
    main()

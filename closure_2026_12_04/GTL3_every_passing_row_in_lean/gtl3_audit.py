#!/usr/bin/env python3
"""GTL3 audit.

Checks: (1) every fact in gtl3_facts.json holds at the pin (line exists, verbatim excerpt, <= 20 words, value string in
the excerpt, file sha256); (2) every `/- fact id -/` literal in the Lean files equals its fact exactly (rational), every
`/- src id -/` names a fact, and every rational literal in a numeric statement is tagged (fact or plant); (3) the Lean
expressions equal the sympy strings (G0a's L2s and P equation; G8a's kinetic entry, Gy, V_ss, the eliminated kinetic
coefficient, the tensor coefficients); the sympy runs held and their twins bit; (4) the table's sub-row words in
GTL3.lean equal TABLE.md's word column at the pin except G8's sub-rows, which equal the decision's words; (5) the cited
SV2 files are byte-equal to the pin; (6) a planted-error run (a wrong literal, a wrong source line) is caught.

    python3 gtl3_audit.py           # writes gtl3_audit.out; exit 0 iff AUDIT PASSES
    python3 gtl3_audit.py --mutate  # the planted-error run; writes gtl3_audit_MUTATE.out; exit 0 iff both are caught
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction

import sympy as sp

PIN = "21f11e37cc"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
LEAN = ["GTL3.lean", "GTL3_MUTATE.lean", "GTL3_PROPOSED.lean", "GTL3_PROPOSED_MUTATE.lean"]
TAB = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
_cache = {}


def raw_at(path):
    if path not in _cache:
        _cache[path] = subprocess.check_output(["git", "show", f"{PIN}:{path}"], cwd=ROOT)
    return _cache[path]


def check_facts(facts):
    fails = []
    for f in facts:
        L = raw_at(f["path"]).decode("utf-8").split("\n")
        if hashlib.sha256(raw_at(f["path"])).hexdigest() != f["sha256"]:
            fails.append(f"fact {f['id']}: sha256 differs")
        if not (1 <= f["line"] <= len(L)) or f["excerpt"] not in L[f["line"] - 1]:
            fails.append(f"fact {f['id']}: excerpt not at {f['path']}:{f['line']}")
        if len(f["excerpt"].split()) > 20:
            fails.append(f"fact {f['id']}: excerpt over 20 words")
        if f["value_str"] not in f["excerpt"]:
            fails.append(f"fact {f['id']}: value string not in excerpt")
    return fails


def lean_value(s):
    s = s.strip()
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1]
    s = s.split(":")[0].strip().replace("^", "**")
    if not re.fullmatch(r"[0-9 /*()+-]+", s):
        raise ValueError(s)
    return Fraction(sp.Rational(sp.sympify(s)))


TAGLIT = re.compile(r"/- (fact|plant) (\S*) ?-/\s*(\([^()]*(?:\([^()]*\))?[^()]*\)|\d+)")
SRC = re.compile(r"/- src (\S+) -/")
RATLIT = re.compile(r"\((\d+)(?: / [0-9 ^]+)? : ℚ\)")


def check_lean(texts, facts):
    fails, n = [], 0
    byid = {f["id"]: f for f in facts}
    for name, text in texts.items():
        for m in TAGLIT.finditer(text):
            kind, fid, lit = m.group(1), m.group(2), m.group(3)
            if kind == "plant":
                continue
            n += 1
            if fid not in byid:
                fails.append(f"{name}: unknown fact {fid}")
                continue
            if byid[fid]["value"] is None:
                fails.append(f"{name}: fact {fid} has no value but is used as a literal")
                continue
            try:
                v = lean_value(lit)
            except Exception as e:
                fails.append(f"{name}: cannot parse literal {lit!r} ({e})")
                continue
            if v != Fraction(sp.Rational(byid[fid]["value"])):
                fails.append(f"{name}: literal {lit} for {fid} != fact value {byid[fid]['value']}")
        for m in SRC.finditer(text):
            if m.group(1) not in byid:
                fails.append(f"{name}: unknown src {m.group(1)}")
        # every rational literal (x : Q) must be directly preceded by a fact or plant tag
        for m in RATLIT.finditer(text):
            pre = text[max(0, m.start() - 60):m.start()]
            if not re.search(r"/- (fact|plant) [^-]*-/\s*\($", pre + "("):
                if not re.search(r"/- (fact|plant) \S* ?-/\s*$", pre):
                    fails.append(f"{name}: untagged rational literal {m.group(0)}")
    return fails, n


def lean_to_sympy(expr, ren):
    e = expr.replace("^", "**").replace("Real.log", "log")
    loc = {k: sp.Symbol(v) for k, v in ren.items()}
    loc["log"] = sp.log
    return sp.sympify(e, locals=loc)


def check_sympy(gtext):
    fails = []
    g0 = json.load(open(os.path.join(HERE, "gtl3_sympy_g0a.json")))
    g0t = json.load(open(os.path.join(HERE, "gtl3_sympy_g0a_TWIN.json")))
    g8 = json.load(open(os.path.join(HERE, "gtl3_sympy_g8a.json")))
    g8t = json.load(open(os.path.join(HERE, "gtl3_sympy_g8a_TWIN.json")))
    if g0["difference"] != "0" or g0["eps0"] != "0" or g0["eps1"] != "0" or g0["undifferentiated"]:
        fails.append("G0a sympy did not hold")
    if g0t["difference"] == "0":
        fails.append("G0a sympy twin did not bite")
    if not g8["KinB_equals_record"] or g8["KinB_has_gamma_L"]:
        fails.append("G8a sympy did not hold")
    if g8t["KinB_equals_record"]:
        fails.append("G8a sympy twin did not bite")
    G, pi = sp.Symbol("G", positive=True), sp.pi
    ren0 = {"r": "r", "phid": "phid", "psid": "psid", "p": "p", "a0": "a0", "K": "K"}
    lean_L2 = ("r^2*(psid^2 - 2*phid*psid)/(2*K) + r^2*(p*phid - (a0^2/K)*(-(K*p)/a0 - Real.log (1 - K*p/a0)))")
    if lean_L2 not in gtext:
        fails.append("GTL3.lean L2s text not found")
    loc = {"r": sp.Symbol("r", positive=True), "a0": sp.Symbol("a0", positive=True), "G": G,
           "phid": sp.Symbol("phid"), "psid": sp.Symbol("psid"), "p": sp.Symbol("p"), "log": sp.log, "pi": pi}
    Kexpr = 4 * pi * G
    lean_sym = lean_to_sympy(lean_L2.replace("Real.log ", "log"), {}).subs(sp.Symbol("K"), sp.Symbol("K"))
    lean_sym = sp.sympify(str(lean_sym), locals={**loc, "K": Kexpr})
    lane_sym = sp.sympify(g0["L2_lane"], locals={**loc, "K": Kexpr})
    rec_sym = sp.sympify(g0["eps2"], locals=loc)
    if sp.simplify(lean_sym - lane_sym) != 0 or sp.simplify(lean_sym - rec_sym) != 0:
        fails.append("G0a: Lean L2s differs from the sympy strings")
    peq = "r^2*(phid - K*p/(1 - K*p/a0))"
    if peq not in gtext:
        fails.append("GTL3.lean P equation text not found")
    peq_sym = sp.sympify(peq.replace("^", "**"), locals={**loc, "K": Kexpr})
    if sp.simplify(peq_sym - sp.sympify(g0["eq_P"], locals=loc)) != 0:
        fails.append("G0a: Lean P equation differs from sympy's dL2/dp")
    ren8 = {"a": "a_", "Nb": "Nb_", "gL": "gamma_L", "H": "H", "K": "K", "k": "k", "Kq2": "Kq2"}
    pairs = [("Kq2*a^3/(4*H^2*K*Nb^3)", g8["Kin_eta0_zz"]), ("a*k^2/(4*H)", g8["Gy_eta0"]),
             ("Nb*k^2*(K*a^2 + gL*k^2)/(2*a)", g8["Vss_eta0"]),
             ("a^3*(K*Kq2*a^2 + 2*K*Nb^2*k^2 + Kq2*gL*k^2)/(4*H^2*K*Nb^3*(K*a^2 + gL*k^2))",
              g8["effective_kinetic_x2_after_sigma"]),
             ("1/(16*K)", g8["tensor_kin"]), ("k^2/(16*K)", g8["tensor_grad"])]
    for le, se in pairs:
        if le not in gtext:
            fails.append(f"GTL3.lean expression not found: {le}")
            continue
        a = lean_to_sympy(le, ren8)
        b = sp.sympify(se, locals={v: sp.Symbol(v) for v in ren8.values()})
        if sp.simplify(a - b) != 0:
            fails.append(f"G8a: Lean {le} != sympy {se}")
    # the K(Q) entry with K'' = 2 mu^2 (G8a_kin_entries) is the record's entry with Kq2 -> 2 mu^2
    if "(2*mu^2)*a^3/(4*H^2*K*Nb^3)" not in gtext:
        fails.append("GTL3.lean kinetic entry with K'' = 2 mu^2 not found")
    return fails


# sub-row words as GTL3.lean's mkTable gives them (G8 sub-rows as decided)
EXPECT = {
    "G0a": ("both", "PASSES"), "G0b": ("both", "FAILS"), "G1": ("both", "PASSES"), "G2": ("both", "FAILS"),
    "G3": ("both", "PASSES"), "G4": ("both", "PASSES"), "G5": ("both", "PASSES"), "G6": ("both", "PASSES"),
    "G7": ("both", "PASSES"), "G9": ("both", "PASSES"), "G10a": ("both", "PASSES"),
    "G10b canonical": ("canonical", "FAILS"), "G10b alt": ("alt", "PASSES"), "G10c": ("both", "FAILS"),
    "G10d": ("both", "FAILS"), "G11a": ("both", "FAILS"), "G11b": ("both", "NOT DECIDED"),
    "G11c": ("both", "PASSES"), "G12": ("both", "PASSES"), "G13a": ("both", "FAILS"),
    "G13b": ("both", "NOT DECIDED"), "G13c": ("both", "NOT DECIDED"), "G13d": ("both", "NOT DECIDED"),
    "G14": ("both", "PASSES"), "G15": ("both", "NOT DECIDED"),
}
G8_DECIDED = {"G8a": "PASSES", "G8b": "PASSES", "G8c": "PASSES"}
G8_FROZEN = {"G8a": "PASSES", "G8b": "NOT DECIDED", "G8c": "FAILS"}
MKTABLE = [
    "[ [passes, fails],", "[passes], [fails], [passes], [passes], [passes],", "[passes], [passes],",
    "[passes, w8b, c.critB],", "[passes],",
    "[passes, (match f with | .canonical => fails | .alt => passes), fails, fails],", "[fails, notDecided, passes],",
    "[passes],", "[fails, notDecided, notDecided, notDecided],", "[passes],", "[notDecided] ]"]


def check_table(gtext):
    fails = []
    L = raw_at(TAB).decode("utf-8").split("\n")
    rows = {}
    for ln in L[36:69]:
        c = [x.strip() for x in ln.split(" | ")]
        if len(c) < 4:
            continue
        rid = c[0].lstrip("| ").replace("*", "")
        foot, word = c[2], c[3].replace("*", "")
        key = rid if rid != "G10b" else f"G10b {foot}"
        rows[key] = (foot, word)
    for k, (foot, word) in EXPECT.items():
        if k not in rows:
            fails.append(f"TABLE row {k} not found")
        elif rows[k] != (foot, word):
            fails.append(f"TABLE row {k}: {rows[k]} != expected {(foot, word)}")
    for k, w in G8_FROZEN.items():
        if rows.get(k, (None, None))[1] != w:
            fails.append(f"TABLE G8 row {k} as committed: {rows.get(k)} != {w}")
    for ln in MKTABLE:
        if ln not in gtext:
            fails.append(f"mkTable line not found in GTL3.lean: {ln}")
    if "def g8cDecided : Causality := ⟨fails, passes, true⟩" not in gtext:
        fails.append("g8cDecided is not (A FAILS, B PASSES, after grading)")
    if "def revised : Table := mkTable g8cDecided passes" not in gtext:
        fails.append("revised table does not use G8b PASSES")
    return fails


def check_cited():
    fails = []
    for f in ("SV2_causality.lean", "SV2_causality_MUTATE.lean"):
        p = os.path.join(ROOT, "fable_independent_2026", "lean_2026", f)
        if open(p, "rb").read() != raw_at(f"fable_independent_2026/lean_2026/{f}"):
            fails.append(f"cited {f} differs from the pin")
    return fails


def run(facts, texts):
    fails = []
    fails += check_facts(facts)
    lf, n = check_lean(texts, facts)
    fails += lf
    fails += check_sympy(texts["GTL3.lean"])
    fails += check_table(texts["GTL3.lean"])
    fails += check_cited()
    return fails, n


def main():
    facts = json.load(open(os.path.join(HERE, "gtl3_facts.json")))["facts"]
    texts = {f: open(os.path.join(HERE, f), encoding="utf-8").read() for f in LEAN}
    out = []
    if "--mutate" not in sys.argv:
        fails, n = run(facts, texts)
        out.append(f"GTL3 audit; pin {PIN}; {len(facts)} facts; {n} tagged literals")
        out += [f"FAIL {x}" for x in fails]
        out.append("AUDIT PASSES" if not fails else f"AUDIT FAILS ({len(fails)})")
        ok, name = not fails, "gtl3_audit.out"
    else:
        t2 = dict(texts)
        t2["GTL3.lean"] = t2["GTL3.lean"].replace("(/- fact R21_val -/ (287 / 100 : ℚ))",
                                                  "(/- fact R21_val -/ (288 / 100 : ℚ))", 1)
        f1, _ = run(facts, t2)
        facts2 = json.loads(json.dumps(facts))
        for f in facts2:
            if f["id"] == "R21_val":
                f["line"] = 78
        f2, _ = run(facts2, texts)
        c1 = any("R21_val" in x for x in f1)
        c2 = any("R21_val" in x for x in f2)
        out.append(f"planted wrong literal (R21 2.87 -> 2.88 in GTL3.lean): {'caught' if c1 else 'NOT CAUGHT'}")
        out += [f"  {x}" for x in f1]
        out.append(f"planted wrong source line (R21_val 79 -> 78): {'caught' if c2 else 'NOT CAUGHT'}")
        out += [f"  {x}" for x in f2]
        ok = c1 and c2
        out.append("BOTH PLANTED ERRORS CAUGHT" if ok else "A PLANTED ERROR WAS NOT CAUGHT")
        name = "gtl3_audit_MUTATE.out"
    print("\n".join(out))
    with open(os.path.join(HERE, name), "w") as fh:
        fh.write("\n".join(out) + "\n")
    sys.exit(0 if ok else 1)


main()

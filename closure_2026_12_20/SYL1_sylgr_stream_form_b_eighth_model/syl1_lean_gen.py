#!/usr/bin/env python3
"""SYL1: write the Lean arithmetic certificate (and its failing twin) from the printed numbers.

Reads syl1_partial.json (or syl1.json when the run is complete) and the mutation outputs.
Bends are rounded as the .out file prints them; cost differences are taken from the json at four
decimals, because two printed decimals tie on one comparison that sits at 2.00 sigma.
The twin negates every statement, so its build must fail.
"""
import os, json, re
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
name = "syl1.json" if os.path.exists(os.path.join(HERE, "syl1.json")) else "syl1_partial.json"
J = json.load(open(os.path.join(HERE, name)))
OUT = open(os.path.join(HERE, name.replace(".json", ".out"))).read()
S = []


def q(x, dp):
    n = round(x * 10 ** dp)
    return f"({n}/{10 ** dp} : ℚ)"


# K1: five source lines (bend within 0.05 deg, d0 within 0.02 kpc), on values printed to four decimals
for m in re.finditer(r"^K1 (\S+)\s+bend ([-+\d.]+) vs source ([-+\d.]+) .*?d0 ([\d.]+) vs ([\d.]+)", OUT, re.M):
    k, b, sb, d, sd = m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5))
    S.append((f"K1_{k}_bend", f"|{q(b, 4)} - {q(sb, 4)}| < (5/100 : ℚ)"))
    S.append((f"K1_{k}_d0", f"|{q(d, 4)} - {q(sd, 4)}| < (2/100 : ℚ)"))
assert len(S) == 10, len(S)

# K3 (FB-A on both footings), K4, K5
for m in re.finditer(r"^K3 FB-(A|v)\s+(\S+)\s+Vc\(R0=[\d.]+\) = ([\d.]+) km/s \(record ([\d.]+)\)", OUT, re.M):
    S.append((f"K3_FB{m.group(1)}_{m.group(2)}", f"|{q(float(m.group(3)), 2)} - {q(float(m.group(4)), 1)}| < (1/2 : ℚ)"))
assert J.get("partial") or sum(1 for n, _ in S if n.startswith("K3_")) == 4
m = re.search(r"^K4 integrator: largest change of a bend on halving the step ([\d.e+-]+) deg .*?return ([\d.e+-]+) kpc", OUT, re.M)
S.append(("K4_step", f"{q(float(m.group(1)), 8)} < (1/100 : ℚ)"))
k5 = J["k5"]; n = 200
se_n = round(k5["null_sd"] / n ** 0.5, 4); se_i = round(k5["inj_sd"] / n ** 0.5, 4)
S.append(("K5_null", f"|{q(k5['null_mean'], 4)} - {q(k5['null_expected'], 4)}| < 3 * {q(se_n, 4)}"))
S.append(("K5_injected", f"|{q(k5['inj_mean'], 4)} - {q(k5['inj_expected'], 4)}| < 3 * {q(se_i, 4)}"))

# Q1 and Q2 for every graded line, on values printed to three (bend) and two (cost) decimals
L = J["lines"]; b0 = L["H0"]["word"]["bend"]
for k, v in L.items():
    w = v.get("word")
    if not w:
        continue
    nm = k.replace("|", "_").replace("-", "")
    S.append((f"Q1_{nm}_not_removed", f"¬ (|{q(w['bend'], 3)}| < 2 * {q(w['sigma_b'], 3)})"))
    if k == "H0":
        assert w["q1"] == "BEND REMAINS"; continue
    inside = f"|{q(w['d'], 3)}| ≤ 2 * {q(w['sigma_d'], 3)}"
    if w["q1"] == "BEND REMAINS":
        S.append((f"Q1_{nm}_remains", inside))
    else:
        S.append((f"Q1_{nm}_changed", f"¬ ({inside})"))
        assert w["bend"] < 0 and b0 < 0                      # both bends negative: sizes compared through the negatives
        S.append((f"Q1_{nm}_direction", f"-{q(w['bend'], 3)} {'<' if 'SMALLER' in w['q1'] else '>'} -{q(b0, 3)}"))
        assert ("SMALLER" in w["q1"]) == (abs(w["bend"]) < abs(b0))
    inD = f"|{q(w['D'], 4)}| ≤ 2 * {q(w['sigma_D'], 4)}"
    if w["q2"] == "FORM B FITS THE TRACK AS WELL":
        S.append((f"Q2_{nm}_as_well", inD))
    else:
        S.append((f"Q2_{nm}_separated", f"¬ ({inD})"))
        S.append((f"Q2_{nm}_sign", f"{q(w['D'], 4)} {'>' if w['q2'] == 'HALO FIELD CLOSER' else '<'} 0"))
    # the FRAGILE flag: one halo line against which the Q2 word differs
    if "pairs" in w:
        diff = [r for r, p in w["pairs"].items() if r != "H0" and p["word"] != w["q2"]]
        assert bool(diff) == w["fragile"], (k, diff)
        for r in diff[:1]:
            p = w["pairs"][r]; inP = f"|{q(p['D'], 4)}| ≤ 2 * {q(p['sigma_D'], 4)}"
            S.append((f"FRAGILE_{nm}_against_{r}", inP if p["word"] == "FORM B FITS THE TRACK AS WELL" else f"¬ ({inP})"))

# Q4 (information): the Newton-baryons line is farther from the track than form B by more than two paired sigma
for ft, v in J.get("q4", {}).items():
    S.append((f"Q4_newton_baryons_farther_{ft}", f"{q(v['D'], 2)} > 2 * {q(v['sigma_D'], 2)}"))

# partial run: fewer than four readings, so no lane word
for ft, v in J["words"].items():
    S.append((f"readings_{ft}", f"({len(v['readings'])} : ℕ) {'<' if J.get('partial') else '='} 4"))
    if not J.get("partial"):
        ws = [L[f"{nm}|{ft}"]["word"] for nm in ("FB-A", "FB-v", "FB-phi", "FB-PD")]
        n1 = len({w["q1"] for w in ws}); n2 = len({w["q2"] for w in ws})
        assert (v["word"].startswith("SYL1-SPLIT-BY-READING")) == (n1 > 1 or n2 > 1), (ft, v["word"], n1, n2)
        S.append((f"lane_word_{ft}_distinct_Q1_words", f"({n1} : ℕ) = 1"))
        S.append((f"lane_word_{ft}_distinct_Q2_words", f"({n2} : ℕ) {'>' if n2 > 1 else '='} 1"))

# mutations (read from their own outputs)
def mout(k):
    for nm in (f"syl1_MUTATE_{k}.out", f"syl1_MUTATE_{k}_partial.out"):
        p = os.path.join(HERE, nm)
        if os.path.exists(p):
            return open(p).read()
    raise SystemExit(f"missing mutation output {k}")
m = re.search(r"bend\(H0\) = ([-+\d.]+)", mout("M1")); S.append(("M1_bites", f"{q(float(m.group(1)), 4)} > 2"))
for m in re.finditer(r"^K3 FB-(A|v)\s+(\S+)\s+Vc\(R0=[\d.]+\) = ([\d.]+) km/s \(record ([\d.]+)\)", mout("M3"), re.M):
    S.append((f"M3_bites_FB{m.group(1)}_{m.group(2)}", f"{q(float(m.group(3)), 2)} - {q(float(m.group(4)), 1)} > 5"))
assert "K1 reproduction of five source lines within 0.05 deg and 0.02 kpc -> FAIL" in mout("M2")
m = re.search(r"^K2 groups from this lane's own frame: Body (\d+) Wall (\d+) Tail (\d+)", mout("M4"), re.M)
S.append(("M4_bites", f"¬ ((({m.group(1)} : ℕ) = 71) ∧ (({m.group(2)} : ℕ) = 21) ∧ (({m.group(3)} : ℕ) = 13))"))
m = re.search(r"^K1 H0\s+bend ([-+\d.]+) vs source ([-+\d.]+)", mout("M2"), re.M)
S.append(("M2_bites", f"¬ (|{q(float(m.group(1)), 4)} - {q(float(m.group(2)), 4)}| < (5/100 : ℚ))"))

words = "; ".join(f"{ft}: {v['word']} [{', '.join(a + ': ' + b for a, b in v['readings'].items())}]" for ft, v in J["words"].items())
HEAD = ("/- SYL1 certificate: printed numbers and the word rules. The Sylgr stream bend with form B's own Milky Way field\n"
        f"   as an eighth model. {'PARTIAL RUN (departure D2): one reading of four, no lane word. ' if J.get('partial') else ''}\n"
        f"   {words}.\n   Arithmetic on the run's own numbers: bends to three decimals as printed, costs to four decimals from the json\n   (two printed decimals tie on one comparison that sits at 2.00 sigma: FB-PD on the alt footing). -/\nimport Mathlib\n")
open(os.path.join(HERE, "SYL1.lean"), "w").write(HEAD + "".join(f"theorem {n} : {s} := by norm_num [abs_le, abs_lt]\n" for n, s in S))
open(os.path.join(HERE, "SYL1_MUTATE.lean"), "w").write(HEAD + "".join(f"theorem {n} : ¬ ({s}) := by norm_num [abs_le, abs_lt]\n" for n, s in S))
print(len(S), "theorems from", name)
for n, s in S:
    print(" ", n, ":", s)

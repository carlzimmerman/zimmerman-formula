#!/usr/bin/env python3
"""RHOC1 check: Q0 (alt footing = critical-density footing, in SI) and every pinned string.

Reads rhoc1_pins.json (same folder). For each pin: the file exists, the excerpt is on the pinned
line (or, if the file has moved lines, anywhere in it, reported as MOVED), and the pinned value
string occurs inside the excerpt. Then recomputes each row's margin per footing from the pinned
values with the rule in the pin file. RHOC1_MUTATE=1 plants a wrong H0 and one wrong pinned value;
the run must then exit non-zero. Read-only; no model is re-run.
"""
import json
import os
import sys
from math import pi, sqrt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("RHOC1_MUTATE") == "1"

fails = 0


def check(name, ok, detail=""):
    global fails
    print(("PASS " if ok else "FAIL ") + name + (" | " + detail if detail else ""))
    if not ok:
        fails += 1


# ---------- Q0 -------------------------------------------------------------------------------
c = 299792458.0
Mpc = 3.0856775814913673e22
G = 6.67430e-11  # cancels; kept to show it
H0_kms = 67.4 if not MUT else 70.0
H0 = H0_kms * 1e3 / Mpc
rho_crit = 3 * H0 ** 2 / (8 * pi * G)
a_cdf = 0.5 * c * sqrt(G * rho_crit)
a_closed = 0.5 * c * H0 * sqrt(3 / (8 * pi))
A_ALT = 1.131203541e-10  # flagship tab:footings
A_CAN = 9.360324825e-11
a_can = 0.5 * c * sqrt(G * 0.6847 * rho_crit)
print(f"H0 = {H0!r} s^-1; rho_crit = {rho_crit!r} kg/m^3")
print(f"a0(CDF) = {a_cdf!r}; closed form 0.5 c H0 sqrt(3/8pi) = {a_closed!r}")
print(f"a0(CDF)/a0(alt printed) - 1 = {a_cdf / A_ALT - 1:.3e}")
print(f"a0(can, Omega_L 0.6847)/a0(can printed) - 1 = {a_can / A_CAN - 1:.3e}")
check("Q0 alt footing equals 0.5 c sqrt(G rho_crit) to 1e-9", abs(a_cdf / A_ALT - 1) <= 1e-9)
check("Q0 G cancels (closed form agrees to 1e-14)", abs(a_closed / a_cdf - 1) <= 1e-14)
check("Q0 canonical cross-check to 1e-9", abs(a_can / A_CAN - 1) <= 1e-9)

# ---------- pins -----------------------------------------------------------------------------
pins = json.load(open(os.path.join(HERE, "rhoc1_pins.json"), encoding="utf-8"))
if MUT:
    pins["pins"][0]["value"] = "9.99e9"
vals = {}
for p in pins["pins"]:
    path = os.path.join(ROOT, p["path"])
    if not os.path.exists(path):
        check(f"pin {p['id']} file", False, p["path"])
        continue
    lines = open(path, encoding="utf-8").read().split("\n")
    on_line = p["line"] <= len(lines) and p["excerpt"] in lines[p["line"] - 1]
    anywhere = p["excerpt"] in "\n".join(lines)
    check(f"pin {p['id']} excerpt at {p['path']}:{p['line']}", on_line or anywhere,
          "" if on_line else ("MOVED" if anywhere else "NOT FOUND"))
    if p.get("value") is not None:
        check(f"pin {p['id']} value {p['value']} inside excerpt", p["value"] in p["excerpt"])
        try:
            vals[p["id"]] = float(p["value"].replace("−", "-").lstrip("+"))
        except ValueError:
            pass

# ---------- margins --------------------------------------------------------------------------
print()
print("row | footing | value | line | margin (positive = pass side) | word re-derived | record word")
for m in pins["margins"]:
    if "value_terms" in m:
        try:
            v = sum(k * vals[i] for i, k in m["value_terms"])
        except KeyError:
            v = None
    else:
        v = vals.get(m["value_id"])
    line = m["line"] if "line" in m else vals.get(m["line_id"])
    if v is None or line is None:
        check(f"margin {m['row']} {m['footing']} inputs pinned", False)
        continue
    sense = m["sense"]  # "le": pass iff v <= line; "ge": pass iff v >= line; "abs_le": |v| <= line
    if sense == "gt":
        margin = v - line
        word = "PASS" if margin > 0 else "FAILS"
    elif sense == "le":
        margin = line - v
    elif sense == "ge":
        margin = v - line
    elif sense == "abs_le":
        margin = line - abs(v)
    else:
        raise ValueError(sense)
    if sense != "gt":
        word = "PASS" if margin >= 0 else "FAILS"
    agree = word == m["record_word_on_line"]
    print(f"{m['row']} | {m['footing']} | {v:g} | {line:g} | {margin:+.6g} | {word} | {m['record_word_on_line']}")
    check(f"margin {m['row']} {m['footing']} re-derived word matches record", agree)

print()
print(f"{fails} FAIL")
print("RHOC1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
sys.exit(1 if fails else 0)

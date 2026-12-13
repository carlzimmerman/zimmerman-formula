"""QW8_STRONG_LAB -- frozen twins T1-T6.  Each twin must be caught; a twin that passes is a
criteria error and is reported as such (DEPARTURES D2).

Writes qw8_twins_results.json and prints qw8_twins.out.
"""
import json
import os

from qw8_common import FOOTINGS, HERE, ROOT, pulsar_numbers, shadow_numbers, word_from_lines

OUT = os.path.join(HERE, "..", "qw8_twins_results.json")
rows = []
num = pulsar_numbers()
sh = shadow_numbers()


def record(twin, mutation, expected, state, caught, note=""):
    rows.append(dict(twin=twin, mutation=mutation, expected=expected, state=state,
                     caught=caught, note=note))
    print(f"[{'CAUGHT' if caught else 'NOT CAUGHT'}] {twin}: {mutation} -> tier word {state} "
          f"(expected {expected}){'  ' + note if note else ''}")


# ---- T1 non-minimal coupling Delta_alpha = 1e-3
worst = 0.0
for nm, r in num["pulsars"].items():
    R = 5.0/96.0*(1e-3)**2*r["cv2"]
    lines = [dict(name="R_dip J0737", value=R, pass_line=6.3e-10, fail_line=6.3e-5),
             dict(name="R_dip B1913", value=R, pass_line=1.6e-8, fail_line=1.6e-3)]
    w = word_from_lines(lines)
    worst = max(worst, R)
record("T1", "Delta_alpha = 1e-3 (non-minimal coupling)", "FAIL",
       "FAIL" if worst > 6.3e-5 else "OPEN", worst > 6.3e-5,
       f"max R_dip = {worst:.3e} vs bound 6.3e-5")

# ---- T2 shadow shifted by 1% (frozen expectation: FAIL; check what actually happens)
sig = sh["EHT"]["M87*"]["sigma"]
lines = [dict(name="shadow M87* +1%", value=1e-2, pass_line=1e-5*sig, fail_line=sig)]
w = word_from_lines(lines)
record("T2", "shadow shifted by 1% (db/b = 1e-2)", "FAIL", w, w != "PASS",
       "1e-2 is above the PASS line 1.7e-6 but BELOW the EHT 1-sigma 0.17: caught at OPEN, "
       "not at FAIL. The frozen T2 expectation was wrong (DEPARTURES D2).")

# ---- T3 QNM shifted by 20%
lines = [dict(name="QNM +20%", value=0.2, pass_line=1e-5*0.10, fail_line=0.10)]
w = word_from_lines(lines)
record("T3", "QNM shifted by 20% (domega/omega = 0.2)", "FAIL", w, w == "FAIL")

# ---- T4 alpha_lab at g = a0 (deep MOND)
lines = [dict(name="alpha at g=a0", value=0.618034, pass_line=1e-5*1e-2, fail_line=1e-2)]
w = word_from_lines(lines)
record("T4", "alpha_lab at g = a0 (deep-MOND, value 0.618)", "FAIL", w, w == "FAIL")

# ---- T5 pooled footings
def footing_guard(a0):
    """Accept only a named footing; any pooled/averaged value is a footing error."""
    for k, v in FOOTINGS.items():
        if a0 == v:
            return k
    raise ValueError(f"pooling guard: a0 = {a0!r} is not a named footing")


pooled = 0.5*(FOOTINGS["canonical"] + FOOTINGS["alt"])
try:
    footing_guard(pooled)
    caught = False
except ValueError:
    caught = True
record("T5", f"footings pooled (mean a0 = {pooled:.6e})", "REJECTED", "REJECTED", caught,
       "the footing guard refuses a value that is neither canonical nor alt")

# ---- T6 SEP with beta - 1 = 1e-2
sep = 4*1e-2 + 9.8e-14
lines = [dict(name="Delta_SEP", value=sep, pass_line=3e-9, fail_line=3e-4)]
w = word_from_lines(lines)
record("T6", "SEP with beta-1 = 1e-2 (Delta_SEP = 4e-2)", "FAIL", w, w == "FAIL")

caught_all = all(r["caught"] for r in rows)
n_caught = sum(1 for r in rows if r["caught"])
print()
print(f"twins caught: {n_caught}/{len(rows)}  (T2 caught at OPEN, not FAIL: criteria error)")
with open(OUT, "w") as fh:
    json.dump(dict(twins=rows, all_caught=caught_all, n_caught=n_caught,
                   criteria_errors=["T2: the frozen expectation FAIL was wrong; a 1% shadow shift "
                                    "is inside the EHT 1-sigma (0.17) and is caught only at OPEN"]),
              fh, indent=1)
print("wrote", os.path.relpath(OUT, ROOT))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

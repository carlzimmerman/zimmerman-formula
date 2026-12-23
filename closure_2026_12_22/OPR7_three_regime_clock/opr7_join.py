"""OPR7: the running intersection of the gates, FROZEN_CRITERIA.md section 6. python3 -B opr7_join.py [sabotage]   sabotage: the switch removed, mu = mu_L at all times."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); J = lambda n: json.load(open(f"{HERE}/opr7_{n}.json")); SAB = len(sys.argv) > 1; L = []
def P(s): L.append(s); print(s)
H, GR, CU, LE, GP = J("health"), J("growth"), J("curves"), J("lensing"), J("groups"); G8 = J("switch") if os.path.exists(f"{HERE}/opr7_switch.json") else None
MUL, THS, ZS, W = (1, 2, 3, 4, 5, 6.3, 8, 10), (0.5, 0.8, 0.95), (1.0, 1.5, 2.0), (0.05, 0.1); ALL = [(t, m, z, w) for t in THS for m in MUL for z in ZS for w in W]
def show(R): return "nothing" if not R else "; ".join(f"theta {t:g}: mu_L " + ", ".join(f"{m:g}" for m in sorted({r[1] for r in R if r[0] == t})) for t in THS if any(r[0] == t for r in R)) + f" ({len(R)} of 144)"
for f in ("canonical", "alt"):
    h = lambda r: f"{r[1]:g}|{r[2]}|{r[3]}"; k = lambda r: f"{f}|{r[0]:g}|{r[1]:g}"
    g = {"G1": lambda r: H[f"a{r[0]}"] and H[f"b_{f}"] and H["c"], "G2": lambda r: H["G2"][h(r)][f] and not SAB, "G3": lambda r: GR[h(r)][f"{r[0]:g}"], "G4": lambda r: H["G4"][h(r)] == "PASS" and not SAB, "G5": lambda r: CU[k(r)]["PASS"], "G6": lambda r: LE[k(r)]["status"] == "PASS", "G7": lambda r: GP[k(r)]["PASS"]}
    alt5 = dict(g, G5=lambda r: CU[k(r)]["strict"]); alt6 = dict(g, G6=lambda r: LE[k(r)]["worst"] is not None and LE[k(r)]["worst"] < 5); alt56 = dict(alt6, G5=alt5["G5"])
    P(f"== {f}{'  SABOTAGE: no switch, mu = mu_L always' if SAB else ''}")
    for nm, q in (("as frozen", g), ("with G5's strict count (b)", alt5), ("with G6 failing only at 5 errors", alt6), ("with both", alt56)):
        run = ALL; word = None
        if nm == "as frozen":
            for n in g: P(f"   {n} alone passes: {show([r for r in ALL if g[n](r)])}")
        for n in q:
            run = [r for r in run if q[n](r)]
            if not run and word is None: word = f"FAILS AT {n}"; break
            last = run
        if word is None: s8 = (G8 or {}).get(f); word = {"PASS": "SURVIVES EVERY GATE TRIED", "NE": "NOT EVALUABLE AT G8", "FAIL": "FAILS AT G8", None: "G8 open"}[s8]
        P(f"   WORD {nm}: {word}" + (f"; left by the gates before: {show(last)}" if word.startswith("FAILS") else f"; region {show(run)}"))
        if nm in ("as frozen", "with G6 failing only at 5 errors"):
            P("      gates that empty the region alone when all others are kept: " + (", ".join(n for n in q if [r for r in ALL if all(q[m](r) for m in q if m != n)]) or "none (dropping any one gate still leaves nothing)") if word.startswith("FAILS") else "")
open(f"{HERE}/opr7_join{'_SABOTAGE' if SAB else ''}.out", "w").write("\n".join(L) + "\n")

"""HSF1 (first program, hsf1_runs.json) beside HSF1B, run by run. python3 -B hsf1b_compare.py > hsf1b_compare.out"""
import sys; sys.argv = ["x", "0"]
import json
from hsf1b_run import *
d = json.load(open(os.path.join(HERE, "..", "HSF1_halo_self_formation", "hsf1_runs.json"))); KEY = {"none": ("flat", 1.0), "X1": ("dense", 1.0), "X3": ("dense", 3.0)}
def key(x): j = x["job"]; return j["foot"], 10.0 ** j["lgM"], str(j["mu"]).replace(".0", ""), HIST.index((float(j["tg"]), float(j["Tg"]), *KEY[j["start_kind"]]))
A1 = {key(x): x for x in d["vote"]}; rep = [k for k in d if k.startswith("rep")]
for k in rep:
    for x in d[k]: A1[key(x)] = x
print(f"{len(A1)} runs of HSF1, repeats used: {rep}"); tot = []
for f in A0:
    for mu in MUS:
        W = []
        for M in MS:
            a = [A1[(f, M, mu, i)] for i in range(12)]; b = [verdict(np.load(os.path.join(FI if mu in ("STEP", "POWER") else OUT, name(f, M, mu, i) + ".npz"))) for i in range(12)]; fa = [bool(x["forms"]) for x in a]; fb = [bool(x[1]) for x in b]; Aa = np.array([x["A"] for x in a]); Ab = np.array([x[2] for x in b]); tot += [(f, M, mu, i, fa[i], fb[i], Aa[i], Ab[i]) for i in range(12)]; W.append((sum(fa), sum(fb)))
            print(f"{f} {mu:5s} {M:.0e}: form {sum(fa)} / {sum(fb)} (HSF1 / HSF1B), same in {sum(x == y for x, y in zip(fa, fb))} of 12; A median {np.median(Aa):.3f} / {np.median(Ab):.3f}; by history " + " ".join(f"{x:.2f}/{y:.2f}" for x, y in zip(Aa, Ab)))
        w = lambda k: "DOES NOT FORM" if sum(q[k] < 6 for q in W) >= 2 else "other"; print(f"   word {w(0)} / {w(1)}")
T = tot; n = len(T); same = sum(t[4] == t[5] for t in T); Aa = np.array([t[6] for t in T]); Ab = np.array([t[7] for t in T]); ey = np.array([t[2] in ("STEP", "POWER") for t in T]); big = np.array([t[1] == 1e11 for t in T])
print(f"\nFORMS the same in {same} of {n}; HSF1 forms {sum(t[4] for t in T)}, HSF1B {sum(t[5] for t in T)}")
for lbl, k in (("constant stiffness", ~ey), ("STEP and POWER, 1e9 and 1e10", ey & ~big), ("STEP and POWER, 1e11", ey & big)):
    dA = np.abs(Aa - Ab)[k]; r = np.log10(np.maximum(Aa[k], 1e-4) / np.maximum(Ab[k], 1e-4)); print(f"{lbl}: A differs by {np.median(dA):.3f} (median), {np.percentile(dA, 90):.3f} (90th per cent), {dA.max():.3f} (largest); ratio HSF1 over HSF1B {10**np.median(r):.2f}, 16th to 84th per cent {10**np.percentile(r, 16):.2f} to {10**np.percentile(r, 84):.2f}; rank correlation {np.corrcoef(np.argsort(np.argsort(Aa[k])), np.argsort(np.argsort(Ab[k])))[0, 1]:.3f}")
print("runs where FORMS differs: " + "; ".join(f"{t[0][:3]} {t[2]} {t[1]:.0e} h{t[3]} ({'HSF1' if t[4] else 'HSF1B'} forms, A {t[6]:.2f}/{t[7]:.2f})" for t in T if t[4] != t[5]))

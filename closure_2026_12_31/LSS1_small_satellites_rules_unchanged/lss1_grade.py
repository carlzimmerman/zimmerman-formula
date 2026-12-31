"""LSS1, question 2: the grade by FROZEN_CRITERIA.md section 3, from the runs of lss1_motion.py. Reads only; fits nothing.

python3 -B lss1_grade.py            what is there so far, and the word of each set if all its runs are in
python3 -B lss1_grade.py write      the same, and lss1_grade.out / lss1_grade.json

Reading (LTF1's): all mass inside 4/3 Rh, in the host less alone with the same draw, dex, mean of the last five outputs.
Lines (LTF1's, not moved): mean of a satellite's draws from -0.035 to +0.045; at most one voting run outside -0.095 .. +0.105.
LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
import numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); sys.path.insert(0, ME)
import lss1_motion as mo
RUNS = mo.BOX + "/runs"; LO, HI, LO1, HI1 = -.035, .045, -.095, .105; LOG = []


def P(s=""): print(s, flush=True); LOG.append(s)
def get(j):
    p = "%s/%s.json" % (RUNS, mo.nm(j)); return json.load(open(p)) if os.path.exists(p) else None
def inner(r): return np.array([q["all"][0] for q in r["out"]])
def last5(r): return float(np.mean(np.log10(inner(r)[-5:])))


def k1(runs):
    """alone: mean of the draws within 0.02 dex at every output, no draw beyond 0.04"""
    d = np.array([np.log10(inner(r) / inner(r)[0]) for r in runs]); return float(np.abs(d.mean(0)).max()), float(np.abs(d).max())


def one(n, SET, mode, Z):
    """per satellite: shifts of the draws in the host less alone, K1 of the lone runs, K4 of the orbit, guard"""
    al = [get((n, SET, "alone", 80000, d, mode)) for d in (1, 2)]; ho = [get((n, SET, "host", 80000, d, mode)) for d in (1, 2)]
    if any(r is None for r in al + ho): return None
    a, b = k1(al); sh = [last5(h) - last5(x) for h, x in zip(ho, al)]; rm = max(abs(h["rmin"] / Z[n]["inner"] - 1) for h in ho)
    ge = max((h["out"][-1]["guard_E"] / h["U0"] if h["U0"] else 0.) for h in ho); cap = sum(r["caps"]["held_at_cap"] + r["caps"]["middle_at_cap"] for r in al + ho)
    return dict(shift=sh, mean=float(np.mean(sh)), k1_mean=a, k1_draw=b, k1=bool(a <= .02 and b <= .04), k4=rm, guard=ge, caps=cap, share=[h["out"][-1]["share"] for h in ho])


def main(write=False):
    Z = mo.sats(); V = json.load(open(ME + "/lss1_weight.json"))["votes_q2"]; OUT = {}
    P("LSS1, question 2: runs in %s" % os.path.relpath(RUNS, ROOT)); n_in = len([f for f in os.listdir(RUNS) if f.endswith(".json")]) if os.path.isdir(RUNS) else 0; P("runs finished: %d" % n_in)
    C = {n: one(n, "P", "control", Z) for n in V}; P("\nordinary control (cold bits as ordinary matter, no meetings)")
    for n in V:
        c = C[n]; P("  %-12s %s" % (n, "not in yet" if c is None else "shift %+.3f %+.3f, mean %+.3f | alone moves %.3f (a draw %.3f) | inner radius off by %.3f%s" % (*c["shift"], c["mean"], c["k1_mean"], c["k1_draw"], c["k4"], "" if LO <= c["mean"] <= HI else "   TORN BY THE TIDE, does not vote")))
    te = [get(j) for j in mo.jobs(["tear"])]; al = {m: get(("sculptor_1", "P", "alone", 80000, 1, m)) for m in ("", "control")}; tear = {}
    P("\ntearing control (Sculptor's body from 80 to 3 kpc must lose more than 0.1 dex)")
    for r in te:
        if r is None or al[r["mode"]] is None: P("  not in yet"); continue
        s = last5(r) - last5(al[r["mode"]]); tear[r["mode"] or "P"] = s; P("  %-8s shift %+.3f, inner radius reached %.1f kpc: %s" % (r["mode"] or "set P", s, r["rmin"], "torn, as it must be" if s < -.1 else "NOT TORN"))
    P("\nsabotage")
    for j, w in zip(mo.jobs(["sab"]), ("the host's settled charge counted as loose, Draco", "every bit told the satellite does not hold it, Sculptor")):
        r = get(j); a = get((j[0], "P", "alone", 80000, 1, ""))
        if r is None or a is None: P("  %s: not in yet" % w); continue
        s = last5(r) - last5(a); P("  %s: shift %+.3f, share G C X %s: %s" % (w, s, " ".join("%.2f" % q for q in r["out"][-1]["share"]), "not kept" if not LO <= s <= HI else "KEPT (the sabotage does not bite)"))
    for SET in "PJ":
        R = {n: one(n, SET, "", Z) for n in V}; P("\nset %s" % SET); done = all(R[n] is not None for n in V) and all(C[n] is not None for n in V)
        if SET == "J":
            A = {n: [get((n, "J", "alone", 80000, d, "")) for d in (1, 2)] for n in V}
            for n in V:
                if all(r is not None for r in A[n]): a, b = k1(A[n]); P("  %-12s alone: mean of the draws moves %.3f, a draw %.3f: K1 %s" % (n, a, b, "holds" if a <= .02 and b <= .04 else "DOES NOT HOLD"))
        for n in V:
            r = R[n]
            if r is None: P("  %-12s not in yet" % n); continue
            P("  %-12s shift %+.3f %+.3f, mean %+.3f | K1 %s (%.3f, %.3f) | K4 off by %.3f | guard %.1e of the push | caps hit %d | share G C X %s" % (n, *r["shift"], r["mean"], "holds" if r["k1"] else "FAILS", r["k1_mean"], r["k1_draw"], r["k4"], r["guard"], r["caps"], " / ".join(" ".join("%.2f" % q for q in s) for s in r["share"])))
        if not done: P("  word: not all runs are in"); continue
        for label, VV in (("with Pegasus IV", V), ("without Pegasus IV", [n for n in V if n != "pegasus_4"])):
            vote = [n for n in VV if R[n]["k1"] and LO <= C[n]["mean"] <= HI and R[n]["k4"] <= .02]; out = [s for n in vote for s in R[n]["shift"] if not LO1 <= s <= HI1]
            ok_tear = all(tear.get(k, 0) < -.1 for k in ("P", "control")) and len(tear) == 2
            if len(vote) < 4 or not ok_tear: w = "NOT EVALUABLE"
            else: w = "CARRIED" if all(LO <= R[n]["mean"] <= HI for n in vote) and len(out) <= 1 and (SET == "P" or all(R[n]["guard"] < .01 for n in vote)) else "NOT CARRIED"
            P("  word of set %s, %s: %s  (%d vote: %s; set aside: %s)" % (SET, label, w, len(vote), ", ".join(vote), ", ".join(n for n in VV if n not in vote) or "none")); OUT["%s %s" % (SET, label)] = dict(word=w, vote=vote, means={n: R[n]["mean"] for n in vote})
    P("\nLSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    if write: open(ME + "/lss1_grade.out", "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(ME + "/lss1_grade.json", "w"), indent=0)


if __name__ == "__main__": main(len(sys.argv) > 1 and sys.argv[1] == "write")

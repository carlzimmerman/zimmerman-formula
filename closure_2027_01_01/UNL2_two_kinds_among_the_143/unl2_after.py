"""UNL2, AFTER THE FACT, no vote: which amount of cold field would the second kind need? Written after unl2.out was read.
TWO as on the page (lit at the law, unlit at its own offset, share free, 15 free numbers), with other amounts for the unlit kind:
a kept share k (the body holds 5.41 / k times its ordinary mass, at the largest concentration the threshold allows), and the
ceiling of the unlit state (so much cold field that its own pull at the radius is the whole threshold, D0 a0).

    python3 -B unl2_after.py task FT:k:K | FT:cap      one fit on both samples, a file each in _external_data/unl2
    python3 -B unl2_after.py list
    python3 -B unl2_after.py table                     -> unl2_AFTER_amount.out
"""
import os, sys, json, time
import numpy as np
import unl2 as Z
KS = (0.33, 0.2, 0.15, 0.1, 0.05)
def fn(name): return "%s/after_%s.json" % (Z.W, name.replace(":", "_"))
def tasks(): return ["%s:%s" % (ft, x) for ft in Z.FTS for x in ["k:%g" % k for k in KS] + ["cap"]]
def cap(X, ft):
    import unl1 as U; out = {}
    for n, x in X.items():
        gN = U.G * x.S.Mb * U.MSUN / (x.S.R * U.KPC) ** 2; out[n] = np.log10((gN + U.D0 * U.A0[ft]) / U.law(gN, U.A0[ft]))
    return out
def off_of(X, ft, q): return cap(X, ft) if q[1] == "cap" else Z.offs(X, ft, float(q[2]), "top")
def run(name):
    if os.path.exists(fn(name)): print("there", name); return
    t0 = time.time(); q = name.split(":"); ft = q[0]; both, fixed, refit = Z.door(); Mix = Z.make_mix(fixed, both); X = Z.real("AC"); off = off_of(X, ft, q)
    m = Mix("AC", ft, X, off); o = dict(name=name, mean_offset=float(np.concatenate(list(off.values())).mean())); o.update(Z.best(m, ft, "AC", 2)); o["seconds"] = time.time() - t0
    json.dump(o, open(fn(name) + ".tmp", "w")); os.replace(fn(name) + ".tmp", fn(name)); print("done", name, "%.0f s" % o["seconds"], flush=True)
def table():
    L = []
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
    miss = [t for t in tasks() if not os.path.exists(fn(t))]
    if miss: print("NOT COMPLETE:", ", ".join(miss)); return
    X = Z.real("AC")
    P("UNL2, AFTER THE FACT, no vote: the amount of cold field the second kind would need. TWO as on the page, 15 free numbers, none of them places the second kind.")
    P("Delta = largest ln posterior of TWO minus that of ONE (one offset for all); +3 and -3 were the page's lines. The rows of k = 1 and 0.5 are the page's own.")
    for ft in Z.FTS:
        one = json.load(open(Z.fn(ft + ":one:AC"))); three = json.load(open(Z.fn(ft + ":three:AC"))); P(); P(ft, "   M(ONE) %.2f;  THREE (second kind at one free offset, 16 numbers): %+.3f, Delta %+.2f" % (one["M"], three["p"]["Du"], three["M"] - one["M"]))
        P("  %-26s %14s %12s %10s %8s %8s %8s   %s" % ("unlit kind", "cold / ordinary", "mean offset", "of the law", "Delta", "unlit", "spread", "starts"))
        rows = [("kept share 1 (least)", "1", json.load(open(Z.fn(ft + ":two:AC:top:1"))), ["k", "1"]), ("kept share 0.5", "0.5", json.load(open(Z.fn(ft + ":two:AC:top:0.5"))), ["k", "0.5"])]
        rows += [("kept share %g" % k, "%g" % k, json.load(open(fn("%s:k:%g" % (ft, k)))), ["k", "%g" % k]) for k in KS] + [("the ceiling of unlit", None, json.load(open(fn(ft + ":cap"))), ["cap"])]
        for tag, k, g, q in rows:
            mo = float(np.concatenate(list(off_of(X, ft, [ft] + q).values())).mean())
            P("  %-26s %14s %+12.3f %10.2f %+8.2f %8.2f %8.3f   %s" % (tag, "%.1f" % (5.41 / float(k)) if k else "without end", mo, 10 ** mo, g["M"] - one["M"], g["p"]["u"], g["p"]["s"], ", ".join("%.2f" % x for x in g["all"])))
    open(Z.HERE + "/unl2_AFTER_amount.out", "w").write("\n".join(L) + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "list": print("\n".join(tasks()))
    elif a[0] == "task": [run(x) for x in a[1:]]
    else: table()

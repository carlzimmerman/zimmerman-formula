"""TRN1 part 2: reads the runs. python3 -B trn1_spin.py -> trn1_spin.out, trn1_spin.json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, os, re, sys; sys.dont_write_bytecode = True; import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.abspath(H + "/../../_external_data/trn1/runs"); sys.path.insert(0, H); import trn1_runs as R; OUT = []; J = {}
def say(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
def read(n):
    t = open("%s/%s.out" % (E, n)).read(); num = lambda l: {k: float(v) for k, v in re.findall(r"([\w]+)=([-\d.e+]+)", l)}; return [num(l) for l in t.splitlines() if l.startswith("TURN")], [num(l) for l in t.splitlines() if l.startswith("SPIN")], t
def at(T, L, k):
    r = np.array([x["R"] for x in T]); return float(np.interp(L, r, [x[k] for x in T]))
ok = True; say("KNOWN ANSWER: FDS1's own Milky Way, all sideways motion the same way round")
for f, a, b in (("canonical", 30.1, 54.4), ("alt", 29.6, 61.4)):
    t = read("mw_%s_1" % f)[2]; a_, b_ = (float(re.search(k + r"=([\d.-]+)", t).group(1)) for k in ("vp8", "vp20")); g = a_ == a and b_ == b; ok &= g; S = read("mw_%s_1" % f)[1]; say("  %s: %.1f and %.1f km/s at 8 and 20 kpc, FDS1 has %.1f and %.1f: %s; its spin parameter, measured: %.4f at 3 billion years, %.4f today (FDS1 had guessed 0.1)" % (f, a_, b_, a, b, "PASS" if g else "FAIL", S[0]["lambda"], S[-1]["lambda"]))
for M in R.MB:
    L = R.disc(M)[3]; say("\n%g Msun, last ring %.1f kpc" % (M, L)); J["%g" % M] = {}
    for f in R.A0:
        o = []; V0 = None
        for s in (0, .3, .6, 1):
            T, S, t = read("m%g_%s_%g" % (M, f, s)); V, vp = at(T, L, "V"), at(T, L, "vp"); V0 = V0 or V; near = [x for x in T if x["n"] > 0]; d = max(abs(x["vp_low"] - x["vp_high"]) / x["V"] for x in T if .3 * L < x["R"] < 1.3 * L); lo = at(T, L, "vp_low") / V; hi = at(T, L, "vp_high") / V
            col = np.interp(L, [x["R"] for x in T], [x["n"] for x in T]); st = at(T, L, "stir") / V; o.append((S[-1]["lambda"], vp / V, np.log10(V / V0), at(T, L / 2, "vp") / at(T, L / 2, "V"), S[-1]["all"], S[0]["all"], d))
            say("  %-9s share %.1f: lambda' %.4f today (%.4f at 3 Gyr); turning over circular speed at the last ring %.3f, at half of it %.3f; speed there %.1f km/s, lost %+.4f dex; low and high layers %.3f %.3f, worst gap %.3f; in-and-out motion %.3f" % (f, s, o[-1][0], S[0]["lambda"], o[-1][1], o[-1][3], V, o[-1][2], lo, hi, d, st))
        o = np.array(o); lam = o[:, 0]; g = lambda x, k: float(np.interp(x, lam, o[:, k])) if x <= lam[-1] else float(o[-1, k] * (x / lam[-1]) ** (1 if k in (1, 3) else 2)); far = .07 > lam[-1]
        J["%g" % M][f] = dict(lam=lam.tolist(), b=o[:, 1].tolist(), loss=o[:, 2].tolist(), b35=g(.035, 1), b70=g(.07, 1), loss35=g(.035, 2), loss70=g(.07, 2), half35=g(.035, 3), gap=float(o[1:, 6].max())); q = J["%g" % M][f]
        say("  %-9s at lambda' 0.035: b = %.3f (half way in %.3f), lost %+.4f dex;  at 0.07: b = %.3f, lost %+.4f dex%s" % (f, q["b35"], q["half35"], q["loss35"], q["b70"], q["loss70"], " (beyond the runs, carried on: b with lambda', loss with its square)" if far else ""))
gap = max(J[m][f]["gap"] for m in J for f in J[m]); say("\nT3, one rate from low to high layers: worst gap %.3f of the circular speed, 0.05 allowed: %s" % (gap, "PASS" if gap < .05 else "MISS")); can = min(J[m][f]["b"][-1] for m in J for f in J[m]); say("Settled charge of the fastest halos turns at %.3f of the circular speed or more: %s" % (can, "IT CAN TURN" if can > .01 else "below 1 per cent")); J["known"] = ok; J["T3"] = gap < .05
# D5, after the first reading missed: the page says SETTLED charge; the lines above mean over charge still falling in too. The same runs again (same numbers to the last digit), with the bits slower than 25 km/s in and out and up and down read alone; layers with fewer than 20 of them on average are left out
import re, glob; w = 0.; m = 0; same = True; thin = 0
for M in R.MB:
    L = R.disc(M)[3]
    for f in R.A0:
        for s in (.3, .6, 1):
            n = "/m%g_%s_%g.out" % (M, f, s); a = re.findall(r"TURN R=.*? n=\d+ \d+", open(R.E + "/runs" + n).read()); t = open(R.E + "/runs2" + n).read(); same &= a == re.findall(r"TURN R=.*? n=\d+ \d+", t)
            for r in re.findall(r"TURN R=(\S+) V=(\S+) .*?set_low=(\S+) set_high=(\S+) nset_low=(\S+) nset_high=(\S+)", t):
                r = [float(x) for x in r]
                if .3 * L < r[0] < 1.3 * L:
                    if min(r[4:]) < 20: thin += 1; continue
                    m += 1; w = max(w, abs(r[2] - r[3]) / r[1])
say("T3 again (D5), settled charge alone, the runs repeated (%s): worst gap %.3f of the circular speed in %d rings, 0.05 allowed: %s; %d rings left out, too little settled charge in one of the layers" % ("same to the last digit" if same else "NOT THE SAME", w, m, "PASS" if w < .05 and same else "MISS", thin)); J["T3_settled"] = bool(w < .05 and same)
json.dump(J, open(H + "/trn1_spin.json", "w"), indent=1); open(H + "/trn1_spin.out", "w").write("\n".join(OUT) + "\nTRN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")

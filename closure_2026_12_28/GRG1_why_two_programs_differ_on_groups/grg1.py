"""GRG1: why do GRH6's two programs differ on groups? python3 -B grg1.py check | run a N | run b N | grade. One small file per run in _external_data/grg1. FROZEN_CRITERIA.md.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time; sys.dont_write_bytecode = True; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); BIG = os.path.join(HERE, "..", "..", "_external_data", "grg1"); FT = ("canonical", "alt"); G2 = ("group1", "group2"); EE = (.4, .25); WB = (650., 700., 725., 750., 775., 800., 850.)
END = "Termination line: GRG1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
def jobs(p):
    """foot, kind, history, start, w_b, seed (second program: and the redshift of the start)"""
    J = [(f, k, e, s, 750., 1) for f in FT for k in G2 for e in EE for s in ("ex", "fo")]; J += [(f, "group2", .4, s, w, 1) for f in FT for s in ("ex", "fo") for w in WB]
    J += [(f, "group2", e, s, 750., n) for n in (2, 3) for f in FT for e in EE for s in ("ex", "fo")]; J += [(f, k, e, s, 750., 1) for f in FT for k in ("XCOP", "CLASH") for e in (.4, .25, .6) for s in ("ex", "fo")]
    J = list(dict.fromkeys(J)); return J if p == "a" else [j + (30.,) for j in J] + [(f, k, e, s, 750., 1, 120.) for f in FT for k in G2 for e in EE for s in ("ex", "fo")]
name = lambda p, j: os.path.join(BIG, p + "_" + "_".join("%g" % x if isinstance(x, float) else str(x) for x in j) + ".json")
def one(x):
    p, j = x; n = name(p, j); t = time.time()
    if not os.path.exists(n):
        import importlib; z = importlib.import_module("grg1_" + p).one(j); z["sec"] = time.time() - t; json.dump(z, open(n + ".t", "w")); os.replace(n + ".t", n)
    return p, j, time.time() - t
get = lambda p, *j: json.load(open(name(p, j)))
def check():
    import numpy as np, grg1_a as A, grg1_b as B; from scipy.integrate import solve_ivp; L = []; ok = []
    def P(s, g=None): L.append(s + ("" if g is None else ": PASS" if g else ": FAIL")); print(L[-1], flush=True); ok.append(g is not False)
    for f in FT:
        o = np.load(A.X + "/grh5v/runs/c_%s_group2_0.4_main.npz" % f); z = A.run(f, "group2", .4); d = float(np.abs(z["K"] / o["K"] - 1).max()); P("1 first program, %s: stored run comes back, largest difference %.1e" % (f, d), d <= 1e-9)
        o = json.load(open(A.X + "/grh6b/cl/%s_group2_0.4.json" % f)); z = B.run(f, "group2", .4); d = float(np.abs(np.array(z["K"]) / np.array(o["K"]) - 1).max()); P("2 second program, %s: stored run comes back, largest difference %.1e" % (f, d), d <= 1e-9)
    b = B.GG.body(2); B.T.BODY["__c"] = b; M = A.M
    for s in ("ex", "fo"):
        ai, ao, (r, v, m, *_) = B.START[s]("__c", .4, (24000, 8000), (4500, 1500)); E = np.concatenate([np.linspace(0, 1, 24001), np.linspace(1, 6, 8001)[1:]]); x = .5 * (E[1:] + E[:-1]); M0 = 6.41 * b["Mt"] / 1e12
        ra, va = A.START[s](x * M0, M.grow(30) / M.grow(.02) * 1.686 * np.maximum(x, .02) ** -.4, M.age(30)); vk = va / M.VK; d = max(float(np.abs(r / ra - 1).max()), float(np.abs(v / vk - 1).max())); P("3 start %s, the two programs' units: largest difference %.1e" % (s, d), d <= 1e-4)
    i = int(np.argmin(np.abs(x - .02))); lam = B.T.OL * B.T.H0 ** 2; tt = {}
    for s in ("ex", "fo"):
        r, v = [y[i] for y in B.START[s]("__c", .4, (24000, 8000), (4500, 1500))[2][:2]]; ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1; Mi = x[i] * 6.41 * b["Mt"]
        tt[s] = solve_ivp(lambda t, y: [y[1], -B.T.G * Mi / y[0] ** 2 + lam * y[0]], (B.T.tofa(1 / 31), 60), [r, v], events=ev, rtol=1e-10, atol=1e-10).t_events[0][0]
    d = 1.686 * .02 ** -.4 * B.T.grow(1 / 31) / B.T.grow(1 / 1.02); th = np.interp(d, B.DL, B.TH); ex = np.pi * B.T.tofa(1 / 31) / (th - np.sin(th))
    P("4 lone shell of 0.02 M0 turns at %.4f of the exact solution with the exact start, %.3f with the first-order one" % (tt["ex"] / ex, tt["fo"] / ex), abs(tt["ex"] / ex - 1) <= .01 and tt["fo"] / ex >= 1.3)
    P("KNOWN ANSWERS: " + ("ALL PASS" if all(ok) else "FAIL")); P(END); open(HERE + "/grg1_check.out", "w").write("\n".join(L) + "\n")
def grade():
    L = []; O = {}
    def P(s=""): L.append(s); print(s)
    m = lambda p, f, k, e, s, w=750., n=1, z=30.: (lambda q: q[0] if isinstance(q, list) else q)(get(p, f, k, e, s, w, n, *((z,) if p == "b" else ()))["miss"])
    known = "ALL PASS" in open(HERE + "/grg1_check.out").read()
    def word(f, n=1):
        own = abs(m("a", f, "group2", .4, "ex", n=n) - m("b", f, "group2", .4, "fo", n=n)); g = {s: abs(m("a", f, "group2", .4, s, n=n) - m("b", f, "group2", .4, s, n=n)) for s in ("ex", "fo")}; w = max(g.values()) / own
        return own, g, "THE START DID IT" if w <= 1 / 3 else "THE START DID PART OF IT" if w <= 2 / 3 else "NOT THE START"
    P("GRG1 grade. Numbers are measured over model, dex, mean of the 20 groups' points; first program / second program")
    for f in FT:
        P(); P("==== %s ====" % f); own, g, w = word(f); O[f] = dict(own=own, gap=g, word=w)
        for k in G2:
            for e in EE: a, b = m("a", f, k, e, "ex"), m("b", f, k, e, "fo"); P("  %s, history %.2f: own starts %+.3f / %+.3f, apart %.3f | exact start in both %+.3f / %+.3f, apart %.3f | first-order start in both %+.3f / %+.3f, apart %.3f" % ("stars equal to gas" if k == "group2" else "no stars", e, a, b, abs(a - b), a, m("b", f, k, e, "ex"), abs(a - m("b", f, k, e, "ex")), m("a", f, k, e, "fo"), b, abs(m("a", f, k, e, "fo") - b)))
        sw = {n: word(f, n) for n in (2, 3)}
        for n in sw: P("  seed %d, history 0.4, stars equal to gas: own %.3f, exact %.3f, first-order %.3f apart: %s" % (n, sw[n][0], sw[n][1]["ex"], sw[n][1]["fo"], sw[n][2]))
        fr = any(sw[n][2] != w for n in sw); O[f]["fragile"] = fr; P("  WORD %s: %s%s" % (f, w if known else "NOT EVALUABLE", ", FRAGILE" if fr and known else ""))
        for p, s, nm in (("a", "ex", "first program, exact start (own)"), ("a", "fo", "first program, first-order start"), ("b", "fo", "second program, first-order start (own)"), ("b", "ex", "second program, exact start")):
            c = [m(p, f, "group2", .4, s, w=x) for x in WB]; st = [abs(c[i + 1] - c[i]) for i in range(len(c) - 1)]; t = "YES" if max(st) >= .15 else "NO"; P("  w_b %s, %s: %s; largest step %.3f%s" % (" ".join("%g" % x for x in WB), nm, " ".join("%+.3f" % x for x in c), max(st), "; TIPPING POINT: " + t if "own" in nm else ""))
            if "own" in nm: O[f]["tipping_" + p] = t
        for k in G2:
            for e in EE: P("  second program begun at redshift 30 and 120, %s, history %.2f: exact %+.3f %+.3f; first order %+.3f %+.3f" % (k, e, m("b", f, k, e, "ex"), m("b", f, k, e, "ex", z=120.), m("b", f, k, e, "fo"), m("b", f, k, e, "fo", z=120.)))
        for k in ("XCOP", "CLASH"):
            for e in (.4, .25, .6):
                q = {(p, s): get(p, f, k, e, s, 750., 1, *((30.,) if p == "b" else ()))["q"] for p in "ab" for s in ("ex", "fo")}; P("  beside, %s, history %.2f, cold mass over the law's at 100 and 300 kpc: exact %.2f %.2f / %.2f %.2f; first order %.2f %.2f / %.2f %.2f" % (k, e, *[q[p, s][i] for s in ("ex", "fo") for p in "ab" for i in (0, 2)]))
    P(); P(END); open(HERE + "/grg1.out", "w").write("\n".join(L) + "\n"); json.dump(O, open(HERE + "/grg1.json", "w"), indent=1)
if __name__ == "__main__":
    os.makedirs(BIG, exist_ok=True); w = sys.argv[1]
    if w == "check": check()
    elif w == "grade": grade()
    else:
        assert "ALL PASS" in open(HERE + "/grg1_check.out").read(); p = sys.argv[2]; J = [(p, j) for j in jobs(p) if not os.path.exists(name(p, j))]; t = time.time(); print(len(J), "to run", flush=True)
        with Pool(int(sys.argv[3])) as q:
            for i, z in enumerate(q.imap_unordered(one, J, 1)): print("%d of %d, %.0f s: %s %s, %.0f s" % (i + 1, len(J), time.time() - t, z[0], z[1], z[2]), flush=True)
        print("done", flush=True)

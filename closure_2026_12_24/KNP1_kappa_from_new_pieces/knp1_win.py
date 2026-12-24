"""KNP1 addendum C: which a0 do the halos themselves ask for? B* (rate G/Theta, a0 = c Theta/N) at other values of N; each galaxy is held against the law of its own a0 with GWP14's lines.
  python3 -W ignore -B knp1_win.py check | run N S|T x x ... | grade        x: a0 over canonical's
Galaxies at x = 1 and 1.2085 (alt) are addendum B's. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; ASK = sys.argv[1:]; sys.argv = ["knp1_set.py", "none"]
from knp1_set import *; ARG = ASK
NC, X_ALT = 2.99792458e8 * 3 * 67.4e3 / 3.0856775814913673e22 / 9.3603e-11, Q.A0["alt"] / Q.A0["canonical"]; HERE = os.path.dirname(os.path.abspath(__file__))
def foot(x):
    f = "canonical" if x == 1 else "alt" if x == X_ALT else "a0x%g" % x
    for z in (Q.A0, T.A0): z[f] = z["canonical"] * x
    for z in (getattr(S.W7, "VS", {}), getattr(S, "VS", {})):
        if "canonical" in z: z.setdefault(f, z["canonical"])   # not used: every run gives its own scale
    return f
GAL = lambda f, v: g_(f, v, (3e11,), FEW) + g_(f, v, (1e9,), SMALL)
def jobx(a): foot(a[0]); return job(a[1])
def back(a):
    f, m, i = a; x = "same_" + f; Q.A0[x], T.A0[x] = Q.A0[f], T.A0[f]
    for z in (getattr(S.W7, "VS", {}), getattr(S, "VS", {})):
        if f in z: z[x] = z[f]
    o, _ = opts("S", f); z, s = galaxy(x, m, i, **o), ld("g", f, m, i, "S"); return f, m, i, max(abs(p - q) for p, q in zip(z["d"], s["d"])), abs(z["R"] / s["R"] - 1)
if __name__ == "__main__":
    md = ARG[0]
    if md == "check":
        ok = True; H = {(3e11, .25): 549, (3e11, .5): 388, (3e11, 2.): 194, (3e11, 4.): 137, (1e9, .25): 32, (1e9, .5): 22, (1e9, 2.): 11, (1e9, 4.): 8}
        for (m, x), h in H.items():
            r = Q.edge(m, foot(x), .08); g = abs(r + Q.ah(m) - h) < max(.01 * h, .5); ok &= g; P_("%s edge of a halo of %.0e Msun at a0 x %g: %.1f kpc, with the disc's own width %.1f; by hand %d" % ("PASS" if g else "FAIL", m, x, r, r + Q.ah(m), h))
        with ProcessPoolExecutor(2) as ex:
            for f, m, i, d, r in ex.map(back, [("canonical", 1e9, 8), ("alt", 1e9, 8)]): g = d < 1e-9 and r < 1e-12; ok &= g; P_("%s a0 set by this route to %s's value: stored run %.0e, history %d, comes back to %.1e dex" % ("PASS" if g else "FAIL", f, m, i, d))
        open(HERE + "/knp1_win_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(not ok)
    if md == "run":
        v, XX = ARG[2], [float(x) for x in ARG[3:]]; J = [(x, a) for z in zip(*[GAL(foot(x), v) for x in XX]) for x, a in zip(XX, z) if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(ARG[1])) as ex:
            for z in as_completed([ex.submit(jobx, a) for a in J]):
                n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-26s %4.0f s  %s" % (n, len(J), time.time() - t, " ".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]), s, ("on " if o["on"] else "OFF") + " worst %+.3f at %.0f of %.0f kpc" % (o["worst"], o["at"], o["R"])), flush=True)
        print("done")
    if md == "grade":
        import glob; OUT = {}
        for v in "ST":
            XX = sorted({1., X_ALT} | {float(os.path.basename(p).split("_")[0][3:]) for p in glob.glob(BIG + "/gal/a0x*_%s.json" % v)}); ok = {}; P_("\nB*, q = %g. a0 over canonical's | N, kappa against the density of empty space | on the law of its own a0, of 4: 3e11, 1e9 | worst miss of each" % K.LAWS[v]("canonical")["graze"])
            for x in XX:
                f = foot(x); J = GAL(f, v); z = [ld(*a) for a in J if os.path.exists(path(a))]
                if len(z) < 8:   # departure D5: closed all the same if two of one mass are off, whatever the missing runs say
                    k = [[ld(*c)["on"] for c in q if os.path.exists(path(c))] for q in (J[:4], J[4:])]; shut = max(q.count(False) for q in k) >= 2
                    P_("  %6.3f  N %6.2f  kappa %.3f  | %s | %s" % (x, NC / x, .5 * x, ", ".join("%d on, %d off, %d not finished" % (q.count(True), q.count(False), 4 - len(q)) for q in k), "NOT allowed" if shut else "cannot tell")); 
                    if shut: ok[x] = False
                    continue
                a, b = z[:4], z[4:]; k = [sum(o["on"] for o in q) for q in (a, b)]; ok[x] = min(k) >= 3; w = lambda q: " ".join("%+.3f@%.2fR" % (o["worst"], o["at"] / o["R"]) for o in q)
                P_("  %6.3f  N %6.2f  kappa %.3f  | %d, %d %s | %s | %s" % (x, NC / x, .5 * x, *k, "allowed    " if ok[x] else "NOT allowed", w(a), w(b)))
            X_ = sorted(ok); A_ = [x for x in X_ if ok[x]]
            if not A_: P_("  nothing allowed"); continue
            lo, hi = min(A_), max(A_); hole = [x for x in X_ if lo < x < hi and not ok[x]]; lb, ub = [x for x in X_ if x < lo], [x for x in X_ if x > hi]
            P_("  allowed from %g to %g; first closed below: %s; first closed above: %s; holes: %s" % (lo, hi, "%g" % max(lb) if lb else "none run", "%g" % min(ub) if ub else "none run", hole or "none"))
            both = ok.get(1.) and ok.get(X_ALT); word = "UNCLEAR" if hole else "today's a0 not allowed on both footings" if not both else "NO WORD ON KAPPA" if not lb and not ub else "ONE SIDE ONLY" if not (lb and ub) else "THE HALOS PICK IT" if hi / lo < 4 else "BOTH SIDES, WIDE"
            P_("  %s: %s" % ("word, one program" if v == "S" else "row, no vote", word)); OUT[v] = dict(allowed=A_, closed=[x for x in X_ if not ok[x]], word=word)
        P_("\n" + END); open(HERE + "/knp1_win.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/knp1_win.json", "w"), indent=0)

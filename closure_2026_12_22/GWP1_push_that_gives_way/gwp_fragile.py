"""GWP1 section 4, the rows that can turn the word, for the settings that decide.
  python3 -W ignore -B gwp_fragile.py run N FOOTING:SETTING ...     j 0.2 and twice the shells, clusters then galaxies
  python3 -W ignore -B gwp_fragile.py grade FOOTING:SETTING ...     -> gwp_fragile.out
Rows read from stored runs: clusters weighed at 50, 150, 200 kpc in place of 100; masses 20 per cent lower; stars twice; common error 0.3. The control without a push is asked the same rows.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp_grid import *
def parse(s): a, t, l = s.split("_"); return (a[0], float(a[1:]), float(t[1:]), int(l[1:]))
J2, TW = (.2, "", {}), (.35, "_x2", None)
def jobs(S):
    c = [(k, f, s, e, .2, "", {}) for f, s in S for e in EE for k in KD] + [(k, f, s, e, .35, "_x2", dict(scale=4)) for f, s in S for e in EE for k in KD]
    g = [(f, M, i, s, .2, "", dict(j=.2)) for f, s in S for M in MG for i in range(12)] + [(f, M, i, s, .35, "_x2", dict(each=12)) for f, s in S for M in MG for i in range(12)]
    return c, g
def gjob2(a):
    f, M, i, s, j, tag, more = a; p = gpath(f, M, i, s, j, tag)
    if not os.path.exists(p):
        t = time.time(); rr, R, d, g, S = galaxy(f, M, i, s[2], **{**dict(j=j), **kw_(s), **more}); y, w, at = on_law(rr, R, d); json.dump(dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), sec=time.time() - t), open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return 0
def gals(f, s, j=.35, tag=""):
    n = []
    for M in MG:
        p = [gpath(f, M, i, s, j, tag) for i in range(12)]; n.append(sum(json.load(open(x))["on"] for x in p) if all(map(os.path.exists, p)) else None)
    return n
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "run":
        c, g = jobs([(x.split(':')[0], parse(x.split(':')[1])) for x in sys.argv[3:]]); n = int(sys.argv[2]); run(cjob, c, n); run(gjob2, g, n); sys.exit()
    ld = lambda p: json.load(open(p)); nop = lambda j, sc=2: (lambda f: (lambda k, e: ld(T.BIG + "/runs/%s_%s_t0_j%g_e%g_nopush.json" % (k, f, j, e))))
    for f in FT:
        P("\n" + f)
        for s in [None] + [parse(x.split(':')[1]) for x in sys.argv[2:] if x.startswith(f + ':')]:
            P(" " + (nm(s) if s else "control, no push")); get = (lambda k, e: ld(cpath(k, f, s, e))) if s else nop(.35)(f)
            for t, key, ce in (("as frozen, 100 kpc", 100., .2), ("weighed at 50 kpc", 50., .2), ("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)):
                w = word(f, get, key, ce); P("   %-26s C %s | at 300 kpc %s | each way alone %+.1f %+.1f: %s" % (t, " ".join("%+5.1f" % x for x in w[1]), " ".join("%+5.1f" % x for x in w[2]), w[3][1], w[3][2], w[0]))
            for t, j, tag in (("sideways motion 0.2", .2, ""), ("twice the shells", .35, "_x2")):
                try: w = word(f, (lambda k, e: ld(cpath(k, f, s, e, j, tag))) if s else (nop(.2)(f) if j == .2 else None)); a = "C %s | at 300 kpc %s: %s" % (" ".join("%+5.1f" % x for x in w[1]), " ".join("%+5.1f" % x for x in w[2]), w[0])
                except (FileNotFoundError, TypeError): a = "clusters not run"
                P("   %-26s %s%s" % (t, a, "; galaxies on the law, of 12, at 1e9 1e10 1e11: %s" % gals(f, s, j, tag) if s else ""))
            if s: P("   galaxies as frozen: %s" % gals(f, s))
    P("\n" + END); open(HERE + "/gwp_fragile.out", "w").write("\n".join(LG) + "\n")

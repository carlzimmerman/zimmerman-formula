"""GWP4 amendment A1 (f4d3c9e949): follow-ups of a footing that reads the first word, setting OWN.
  python3 -W ignore -B gwp4_follow.py run N canonical [alt]   |   grade canonical [alt]   -> gwp4_follow_FOOT.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp4 import *; import gwp_groups as GG; os.makedirs(BIG + "/fo", exist_ok=True); S = "OWN"
def pth(a): return BIG + "/fo/" + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a) + ".json"
POW4 = None
def cl4(on):
    """clusters with the power 4 in place of 8"""
    global POW4
    if on and POW4 is None:
        o = BIG + "/cl4pow4.dylib"; s = W3.sub(W3.sub(W3.source("gwp_cluster.c"), CH["gwp_cluster.c"]), [("{ x *= x; x *= x; return x * x; }", "{ x *= x; return x * x; }")]); c = BIG + "/pow4_%d.c" % os.getpid(); open(c, "w").write(s); subprocess.check_call(["clang", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", c + ".dylib", c, "-lm"]); os.replace(c + ".dylib", o); os.remove(c); POW4 = C.CDLL(o); POW4.gwp_run.restype = C.c_long; C.c_double.in_dll(POW4, "QZ").value = 1.
    L.CL = POW4 if on else NEW[0]
def fjob(a):
    p = pth(a); t = time.time()
    if os.path.exists(p): return p
    if a[0] == "c":
        _, k, f, e, tau, j, scale, pw = a; cl4(pw == 4); o = cluster(GG.body(int(k[-1])) if k.startswith("group") else k, f, e, S, tau=tau, j=j, scale=scale); cl4(False); o["sec"] = time.time() - t; save(p, o)
    else: _, f, M, i, tau, j, each = a; rr, R, d, g, B = galaxy(f, M, i, S, tau=tau, j=j, each=each); y, w, at = L.on_law(rr, R, d); save(p, dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), band=B, sec=time.time() - t))
    return p
def jobs(f):
    c = lambda E, tau=2., j=.35, scale=2, pw=8, kinds=KD: [("c", k, f, e, tau, j, scale, pw) for e in E for k in kinds]; g = lambda MM_, tau=2., j=.35, each=6: [("g", f, M, i, tau, j, each) for M in MM_ for i in range(12)]
    return c((.4,), scale=4) + c((.4, .25), pw=4) + c(EE, kinds=("group1", "group2")) + g((3e11,)) + c((.4, .25), tau=1.5) + c((.4, .25), tau=3.) + g((1e9,), each=12) + g(MG, j=.2) + c(EE, j=.2) + g((1e9, 1e11), tau=1.5) + g((1e9, 1e11), tau=3.)
if __name__ == "__main__":
    md = sys.argv[1]; FO = [x for x in sys.argv[2:] if x in FT]
    if md == "run":
        J = [a for f in FO for a in jobs(f) if not os.path.exists(pth(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(fjob, J)):
                if (i + 1) % 20 == 0: print("follow", i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", len(J), "%.0f s" % (time.time() - t)); sys.exit()
    for f in FO:
        LG.clear(); P("%s, setting OWN, only calm charge makes the push: follow-ups of amendment A1" % f); fr, but = [], []
        W = lambda tau=2., j=.35, scale=2, pw=8, E=EE: G.word(f, lambda k, e: ld(pth(("c", k, f, e if e in E else E[-1], tau, j, scale, pw))), 100., .2); N = lambda M, tau=2., j=.35, each=6: [ld(pth(("g", f, M, i, tau, j, each))) for i in range(12)]; cnt = lambda q: sum(a["on"] for a in q)
        for tx, key, ce in (("weighed at 150 kpc", 150., .2), ("weighed at 200 kpc", 200., .2), ("masses 20 per cent lower", "low", .2), ("stars twice as heavy", "stars", .2), ("common error 0.3", 100., .3)):
            b, a = cw(S, f, key, ce), ctl(f, key, ce); fr += [tx] * (a[0] == "FITS" and b[0] != "FITS"); P("  %-34s C %s | %s: %s; control %s" % (tx, F_(b[1]), F_(b[2]), b[0], a[0]))
        b = W(scale=4, E=(.4,)); n = cnt(N(1e9, each=12)); fr += ["twice the shells"] * (b[0] != "FITS" or n < 10); P("  %-34s C at history 0.4 %+.1f | %+.1f: %s; galaxies at 1e9 %d of 12" % ("twice the shells", b[1][0], b[2][0], b[0], n))
        n = [cnt(N(M, j=.2)) for M in MG]; fr += ["galaxies with sideways motion 0.2"] * (min(n) < 10); P("  %-34s %s of 12" % ("galaxies with sideways motion 0.2", n)); b = W(j=.2); P("  %-34s C %s | %s: %s (the control does not fit on this row: no vote)" % ("clusters with sideways motion 0.2", F_(b[1]), F_(b[2]), b[0])); yes = []
        for tau in (1.5, 3.): b = W(tau=tau, E=EE[:2]); n = [cnt(N(M, tau=tau)) for M in (1e9, 1e11)]; yes.append(b[0] == "FITS" and min(n) >= 10); P("  %-34s C at histories 0.4, 0.25 %s | %s: %s; galaxies at 1e9, 1e11 %s of 12: %s" % ("tau %g" % tau, F_(b[1][:2]), F_(b[2][:2]), b[0], n, "passes" if yes[-1] else "does not pass"))
        gm = {}
        for e in EE: x, y = sorted(GG.miss(f, ld(pth(("c", "group%d" % st, f, e, 2., .35, 2, 8)))["q"], st) for st in (1, 2)); gm[e] = x <= .1 and y >= -.1; P("  %-34s measured over model %+.3f to %+.3f dex: %s" % ("groups, history %.2f" % e, x, y, "GROUPS AGREE" if gm[e] else "GROUPS MISS, too %s" % ("light" if x > 0 else "heavy")))
        q = N(3e11); but += ["GROUPS MISS"] * (not gm[.4]) + ["LARGE GALAXIES FAIL"] * (cnt(q) < 10); P("  %-34s %d of 12 on the law, middle miss %+.3f, worst %+.3f dex; smallest M in the last 1 Gyr %.2f" % ("galaxies of 3e11 Msun", cnt(q), float(np.median([a["worst"] for a in q])), max((a["worst"] for a in q), key=abs), min(b[1] for a in q for b in a["band"] if b[0] > Q.T0 * Q.TU - 1.02)))
        b = W(pw=4, E=EE[:2]); P("  %-34s C at histories 0.4, 0.25 %s | %s: %s (no vote)" % ("power 4 in place of 8, clusters", F_(b[1][:2]), F_(b[2][:2]), b[0]))
        wd = ("NARROW, " if not any(yes) else "") + ("FRAGILE (%s), " % "; ".join(fr) if fr else "not fragile, ") + ("BUT " + "; ".join(but) if but else "groups and large galaxies pass"); P("  ADDED TO THE WORD OF %s: %s" % (f, wd)); P(END); json.dump(dict(narrow=not any(yes), fragile=fr, but=but), open(HERE + "/gwp4_follow_%s.json" % f, "w")); open(HERE + "/gwp4_follow_%s.out" % f, "w").write("\n".join(LG) + "\n")

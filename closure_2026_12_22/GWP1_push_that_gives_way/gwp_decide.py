"""GWP1: the frozen grade of sections 2 to 4 with only the runs that can change a word.  python3 -W ignore -B gwp_decide.py run N | last N | grade
Lines, settings, histories and words are those of FROZEN_CRITERIA.md. A setting counts for the lane only if galaxies HOLD and clusters are not SHUT, so for each setting and footing the runs stop as soon as
- three of the twelve galaxies at one mass are off the law (10 of 12 cannot be reached any more: FAILS), or
- the cluster word is certain: 0.4 and 0.25 both inside the lines (FITS); or C at 0.4 or 0.25 below 5 while FITS is out of reach (CANNOT TELL).
last: once a footing has a setting that galaxies HOLD and clusters neither fit nor shut, only FITS with HOLDS can change its word, so a setting also ends when it cannot FIT.
Order: the smallest galaxies with histories 3, 4, 5 (the poorest supply; seen to miss with loss form L2), then clusters, then the other galaxies. The order cannot change a word.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp_grid import *
ORD = [3, 4, 5] + [i for i in range(12) if i not in (3, 4, 5)]; ld = lambda p: json.load(open(p)) if os.path.exists(p) else None
def gal(f, s, M, go, lim=12):
    """(on, off, asked) at this mass; go: make missing runs, until three are off"""
    on = off = 0
    for i in ORD[:lim]:
        if go and off >= 3: break
        o = gjob((f, M, i, s, .35, "", {})) if go else ld(gpath(f, M, i, s))
        if o: on += o["on"]; off += not o["on"]
    return on, off
def clu(f, s, go):
    """the word of section 2, or None while open; C with sign at 100 and 300 kpc by history"""
    z = {}
    for e in EE:
        o = [cjob((k, f, s, e, .35, "", {})) if go else ld(cpath(k, f, s, e)) for k in KD]
        if all(o): a, b = score(f, *o), score(f, *o, 300.); z[e] = (a[0], b[0], bool(abs(a[0]) < 3 and abs(a[1]) < 3 and abs(a[2]) < 3 and abs(b[0]) < 3), a[1], a[2])
        if go and word_(z): break
    return word_(z), z
def word_(z):
    g = lambda e: z[e][2] if e in z else None
    if g(.4) and (g(.25) or g(.6)): return "FITS"
    nofit = g(.4) is False or (g(.25) is False and g(.6) is False)
    if nofit and any(abs(v[0]) < 5 for v in z.values()): return "CANNOT TELL"
    return "SHUT" if len(z) == 3 and all(abs(v[0]) >= 5 for v in z.values()) else None
def task(a):
    f, s = a
    if gal(f, s, 1e9, True, 3)[1] >= 3: return f, nm(s), "fails at 1e9 already"
    w = clu(f, s, True)[0]
    if w == "SHUT": return f, nm(s), "clusters SHUT"
    for M in MG:
        if gal(f, s, M, True)[1] >= 3: return f, nm(s), "clusters %s, galaxies FAIL at %.0e" % (w, M)
    return f, nm(s), "clusters %s, galaxies HOLD" % w
def middle(f):
    """is there already a setting on this footing that galaxies HOLD and clusters neither fit nor shut?"""
    return any(clu(f, s, False)[0] == "CANNOT TELL" and all(gal(f, s, M, False)[0] >= 10 for M in MG) for s in SET)
def last(a):
    """once such a setting stands, only a setting that FITS clusters and HOLDS galaxies can still change the word of the footing"""
    f, s = a
    if gal(f, s, 1e9, True, 3)[1] >= 3: return f, nm(s), "fails at 1e9 already"
    z = {}
    for e in EE:
        if e == .6 and z[.25]: break
        for k in KD:
            o = cjob((k, f, s, e, .35, "", {}))
        a, b = [score(f, *[ld(cpath(k, f, s, e)) for k in KD], r) for r in (100., 300.)]; z[e] = bool(max(map(abs, a)) < 3 and abs(b[0]) < 3)
        if not z[.4]: return f, nm(s), "cannot FIT clusters: C at 0.4 %+.1f (each way alone %+.1f %+.1f), at 300 kpc %+.1f" % (*a, b[0])
    if not (z[.25] or z.get(.6)): return f, nm(s), "cannot FIT clusters: 0.4 only"
    for M in MG:
        if gal(f, s, M, True)[1] >= 3: return f, nm(s), "clusters FITS, galaxies FAIL at %.0e" % M
    return f, nm(s), "clusters FITS, galaxies HOLD"
TK = [(f, s) for s in sorted(SET, key=lambda s: (s[3] == 2, s[0] == "A", s[2], s[1])) for f in FT]
if __name__ == "__main__":
    assert "ALL PASS" in open(HERE + "/gwp_check.out").read()
    if sys.argv[1] == "run":
        t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            from concurrent.futures import as_completed
            for q in as_completed([ex.submit(task, a) for a in TK]): print("%5.0f s " % (time.time() - t), *q.result(), flush=True)
        sys.exit()
    if sys.argv[1] == "last":
        for f in FT: assert middle(f), f
        t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            from concurrent.futures import as_completed
            for q in as_completed([ex.submit(last, a) for a in sorted(TK, key=lambda a: (a[1][3] == 2, a[1][0] == "B"))]): print("%5.0f s " % (time.time() - t), *q.result(), flush=True)
        sys.exit()
    F_ = lambda x: "%+5.1f" % x; OUT = {}
    for f in FT:
        c = word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e)))); P("\n%s\ncontrol, no push: C at 100 kpc (histories 0.4, 0.25, 0.6) %s: %s" % (f, " ".join(map(F_, c[1])), c[0]))
        P("setting (rule and number, tau, loss form): galaxies on / off the law at 1e9, 1e10, 1e11 (stopped at three off) | clusters: C at 100 and 300 kpc by history (plus: too light)")
        for s in SET:
            G = [gal(f, s, M, False) for M in MG]; gw = "FAILS" if max(x[1] for x in G) >= 3 else "HOLDS" if min(x[0] for x in G) >= 10 else "open"; w, z = clu(f, s, False)
            OUT[f + "|" + nm(s)] = dict(galaxies=gw, on_off=G, cluster=w, C={str(e): z[e][:2] for e in z}); P("  %-12s %s %-5s | %s  %s" % (nm(s), "  ".join("%2d/%d" % x for x in G), gw, "; ".join("%g: %s %s" % (e, F_(z[e][0]), F_(z[e][1])) for e in z), w or ("no longer needed" if gw == "FAILS" or (.4 in z and not z[.4][2]) else "open")))
        o = {k.split("|")[1]: v for k, v in OUT.items() if k.startswith(f + "|")}; win = [k for k, v in o.items() if v["cluster"] == "FITS" and v["galaxies"] == "HOLDS"]; mid = [k for k, v in o.items() if v["cluster"] == "CANNOT TELL" and v["galaxies"] == "HOLDS"]; opn = [k for k, v in o.items() if not (v["galaxies"] == "FAILS" or v["cluster"] == "SHUT" or (v["cluster"] and v["galaxies"] == "HOLDS"))]
        o_z = {nm(s): {e: v[2] for e, v in clu(f, s, False)[1].items()} for s in SET}
        wd = "NOT EVALUABLE" if c[0] != "FITS" else "WINDOW" if win else "CANNOT TELL" if mid and not [k for k in opn if 0.4 not in o_z[k] or o_z[k][.4]] else "NOT COMPLETE" if opn else "NO WINDOW"; nb = len({(k[0], k.split("_")[0]) for k in win})
        OUT[f] = dict(word=wd, window=win, mid=mid, open=opn); P("WORD %s: %s%s %s%s" % (f, wd, ", NARROW" if win and nb == 1 and not opn else "", ", ".join(win or mid), "; still open: %d settings" % len(opn) if opn else ""))
    json.dump(OUT, open(HERE + "/gwp_grade.json", "w"), indent=0); P("\n" + END); open(HERE + "/gwp_grade.out", "w").write("\n".join(LG) + "\n")

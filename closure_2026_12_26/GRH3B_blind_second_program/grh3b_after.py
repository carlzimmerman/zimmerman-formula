"""GRH3B, after the vote was read, changes no word: the other reading of one silent point, on all runs. Charge that still spreads and never turned does not touch other charge that still spreads (GWP14B's choice, told in GWP14's result page).
And: is the main outcome a matter of numbers (another seed; nodes, places and steps half as wide); when does charge settle.
  nice -n 10 python3 -W ignore -B grh3b_after.py N -> grh3b_after.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from grh3b_lib import *; import grh3b_lib as B, grh3b as V, gwp_grid as G
HERE = os.path.dirname(os.path.abspath(__file__)); FTS, MG, MW, FEW = V.FTS, V.MG, V.MW, V.FEW
def cl_nosp():
    """the cluster program with the mark 'still spreads' set (st 0), which only the galaxy program had"""
    big = B.BIG + "/after"; os.makedirs(big, exist_ok=True); c0 = P.change; P.BIG = big
    P.change = lambda n, s: rep(c0(n, s), "TURN(nc, o, r, v, m, V, sg, dt,", "for (int i = 0; i < nc; i++) SPR[i] = st[i] == 0; TURN(nc, o, r, v, m, V, sg, dt,")
    x = P.build("gwp_cluster.c", "cl_after.dylib", ["-ffast-math"]); P.change = c0; P.BIG = B.BIG; y = B.NEW[0]; x.gwp_run.restype = C.c_long
    for k in ("sct_now", "th_now", "tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr", "st_now", "w_now", "node_k", "sh_r", "sh_a", "books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = getattr(y, k).restype
    x.books_reset.argtypes = [C.c_ulonglong]; B.NEW = (x, B.NEW[1])
def when(f, M, i, nosp):
    """share of the galaxy's own charge that is settled, and that has turned, at 0.2, 0.5, 1, 2, 4 Gyr"""
    use(B.NEW); S.rule(); x = B.NEW[1]; grh(x, nosp=nosp); W.law(x, LAW); put(x, HN=math.log(1.05), STP=6., QZ=0., BAND=1.); W5.start(x, 1e6, 1, 1.); s, t = Q.grown(f, M, "HUBBLE", Q.REAL[i], streams=True, j=.35, y0=.08, each=6, cdt=.1, fine=1., n1=1200); s.p.Ec, s.p.sc, s.p.form = 1e30, 1e7, 1; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); o = []
    for T1 in (.2, .5, 1., 2., 4.):
        x.slow(C.byref(s.p), t, T1 / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e7 / Q.TU, .05, s.met, s.gone); t = T1 / Q.TU; k = s.reg > 0; o.append((T1, float(arr(x, "st_now", len(s.R))[k].mean()), float((s.L2[k] >= 0).mean())))
    return o
def job(a):
    if a[0] == "when": return a, when(*a[1:])
    r = a[4]; p = V.path(a)
    if not os.path.exists(p):
        o = dict(nosp=dict(nosp=1.), seed=dict(seed=2), fine=dict(nodes=2.5, bins=2.))[r]
        if a[0] == "c": cl_nosp() if B.NEW[0]._name.find("after") < 0 else 0; z = clu(a[2], a[1], a[3], **o)
        else: z = gal(a[1], a[2], a[3], **o)
        json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return a, None
if __name__ == "__main__":
    J = [("g", f, M, i, "nosp") for f in FTS for M in (MW, *MG) for i in range(12)] + [("c", f, k, e, "nosp") for f in FTS for k in V.KD for e in V.H3] + [("g", f, M, i, r) for f in FTS for M in (1e10, 1e11) for i in (0, 9) for r in ("seed", "fine")] + [("when", f, 6.6e10, i, n) for f in FTS for i in (0, 9) for n in (0., 1.)]; L = []
    def P_(s): print(s, flush=True); L.append(s)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(ex.map(job, J))
    ld = V.ld
    for f in FTS:
        P_("\n[%s] charge that still spreads does not touch charge that still spreads (no vote)" % f)
        for M in MG:
            q = [ld("g", f, M, i, "nosp") for i in range(12)]; n, n6 = sum(z["on"] for z in q), sum(z["on"] for z in q[:6]); w = max(q, key=lambda z: abs(z["worst"])); P_("  %.0e Msun: %d of 12, %d of histories 0 to 5: %s; worst %+.3f at %.0f of %.0f kpc (history %d); worst miss by history %s; broken inside R at most %.4f" % (M, n, n6, "HOLDS" if n >= 10 and n6 >= 5 else "DOES NOT HOLD", w["worst"], w["at"], w["R"], q.index(w), " ".join("%+.3f" % z["worst"] for z in q), max(z["free"][-1] for z in q)))
        q = [ld("g", f, MW, i, "nosp") for i in range(12)]; top = [max(z["share"][:7]) for z in q]; P_("  6.6e10 Msun: share of the push spared in %d of 12; largest %.4f; by history %s; largest at 20 30 45 60 80 100 kpc and R: %s; on the law %d of 12, worst %+.3f" % (sum(x <= .1 for x in top), max(top), " ".join("%.3f" % x for x in top), " ".join("%.3f" % max(z["share"][j] for z in q) for j in range(7)), sum(z["on"] for z in q), max((z["worst"] for z in q), key=abs)))
        w = G.word(f, lambda k, e: ld("c", f, k, e, "nosp")); P_("  clusters at 0.4, 0.25, 0.6: %s; C at 100 kpc %s, at 300 kpc %s" % (w[0], " ".join("%+.2f" % x for x in w[1]), " ".join("%+.2f" % x for x in w[2])))
        P_("  the voting reading, is it the numbers? worst miss, main | another seed | half as wide: " + "; ".join("%.0e history %d %s" % (M, i, " | ".join("%+.3f" % ld("g", f, M, i, r)["worst"] for r in ("main", "seed", "fine"))) for M in (1e10, 1e11) for i in (0, 9)))
        for n in (0., 1.): P_("  6.6e10 Msun, share settled (share turned round) at 0.2, 0.5, 1, 2, 4 Gyr, %s: %s" % ("other reading" if n else "voting reading", "; ".join("history %d " % i + " ".join("%.2f (%.2f)" % z[1:] for z in R["when", f, 6.6e10, i, n]) for i in (0, 9))))
    P_("\n" + END); open(HERE + "/grh3b_after.out", "w").write("\n".join(L) + "\n")

"""LTS2 (FROZEN_CRITERIA.md 56ad9461fd): LTS1's program with its two faults mended and the changed joining rule. LTS1's lts1.py, lts1.c and ltsj.py are read, not written; the pieces below are put in.
python3 -W ignore -B lts2.py run SET GAL ORB N [name=value ...]    SET: P or J; join=0 LTS1's law, join=1 change 1 (slower than vj km/s against the other halo's middle), join=2 change 2 (at rest there)"""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT_ = os.path.dirname(os.path.dirname(HERE)); L1 = os.path.dirname(HERE) + "/LTS1_the_last_two_sets_each_as_one"
def swap(t, *L):
    for a, b in L: assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
    return t
MID = "    def mid(): c = np.median(x[:NS], 0); z = ((x[:NS] - c) ** 2).sum(1) < 100; return (x[:NS][z].mean(0), v[:NS][z].mean(0)) if z.any() else (c, np.median(v[:NS], 0))\n"
MID2 = '''    cen = [None]
    def mid():      # M1: from the last middle, not from the median of all stars
        p = x[:NS]; c = np.median(p, 0) if cen[0] is None else cen[0]
        for _i in range(30):
            q2 = ((p - c) ** 2).sum(1); z = q2 < 100
            if z.sum() < 20: z = q2 <= np.partition(q2, 19)[19]
            e_ = p[z].mean(0); far_ = np.abs(e_ - c).max(); c = e_
            if far_ < 1e-3: break
        cen[0] = c; return c, v[:NS][z].mean(0)
'''
BAR = '''def bar(s, wc, wg, Hg, Hc, join, V):
    """heights as the meetings see them: a halo a bit may not join lies out of reach (1e30). s: 0 broken, 1 settled in the galaxy, 2 in the cluster; wc, wg: speed against the cluster's and the galaxy's middle"""
    if not join: return Hg, Hc
    fc, fg = (wc >= V, wg >= V) if join == 1 else (np.where(s == 0, wc >= V, True), np.where(s == 0, wg >= V, True)); return np.where((s != 1) & fg, 1e30, Hg), np.where((s != 2) & fc, 1e30, Hc)
'''
RC = "rc = (nrm3(w) <= vc / 6).astype(float)\n"
RC2 = RC + '''            if o["join"]:
                h0 = Hc
                if o["join"] == 2 and rounds % 10 == 0: z = (s == 1) & (rc > .5) & (Hc < Hg); s[z] = 2; cnt[21] += z.sum()
                g0 = Hg; Hg, Hc = bar(s, nrm3(w), np.sqrt(u2), Hg, Hc, o["join"], o["vj"]); cnt[22] += ((s == 1) & (h0 < g0) & (Hc > 1e29)).sum(); cnt[23] += ((s == 1) & (h0 < g0)).sum()
'''
GUARD = "en[0] += w[i] * (Q / (8 * dt_) + .5 * qq / s_);"
def source(j):
    if j:
        t = swap(open(L1 + "/ltsj.py").read(), ("ME_ = os.path.dirname(os.path.abspath(__file__))", "ME_ = %r" % L1), ("/_external_data/lts1", "/_external_data/lts2"), ('exec(compile(s_, ME_ + "/lts1.py(J)", "exec"), globals())', ""),
            (GUARD, "if (dt_ <= 1e-9 * a1 * a2 || s_ <= 1e-9 * F[0][0] || Q > 800 * dt_ || qq > 200 * s_) { z[0] = z[1] = z[2] = 1; z[3] = z[4] = z[5] = 0; __sync_fetch_and_add(&GUARD_, 1); continue; }\n    " + GUARD), ("static long *HOT_;", "long guards(void) { return GUARD_; }\nstatic long *HOT_;"), ('JEL = r"""\n', 'JEL = r"""\nstatic long GUARD_ = 0;\n'), ("resets=sh['n'], ", "resets=sh['n'], guard=int(_.guards()), "))
        n = {"__name__": "ltsj", "__file__": L1 + "/ltsj.py"}; exec(compile(t, "ltsj.py", "exec"), n); s = swap(n["s_"], ("class Law(Shells):", "_.guards.restype = ctypes.c_long\nclass Law(Shells):"))
    else: s = swap(open(L1 + "/lts1.py").read(), ("/_external_data/lts1", "/_external_data/lts2")).replace('ME + "/lts1.c"', repr(L1 + "/lts1.c"))
    if j: s = swap(s, ("/_external_data/lts1", "/_external_data/lts2"))
    return swap(s, (MID, MID2), (RC, RC2), ("still=1., hot=1.25)", "still=1., hot=1.25, join=0, vj=750.)"), ("class Law(Shells):", BAR + "class Law(Shells):"))
def load(j, name="lts2"): n = {"__name__": name, "__file__": os.path.abspath(__file__)}; exec(compile(source(j), "lts1.py + lts2.py" + " + ltsj.py" * j, "exec"), n); return n
if __name__ == "__main__": load(sys.argv[2] == "J", "__main__")

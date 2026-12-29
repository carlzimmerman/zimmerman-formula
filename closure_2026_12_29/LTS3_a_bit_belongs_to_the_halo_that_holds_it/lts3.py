"""LTS3 (FROZEN_CRITERIA.md 30483b961b): LTS2's program with a third joining rule, join=3: a bit of charge belongs to the halo that holds it. LTS1's and LTS2's files are read, not written; the pieces below are put in.
python3 -W ignore -B lts3.py run SET GAL ORB N [name=value ...]    SET: P or J; join=1, 2 are LTS2's changes, join=3 the rule of this lane"""
import os, sys; sys.dont_write_bytecode = True
ME = os.path.dirname(os.path.abspath(__file__)); L2 = os.path.dirname(os.path.dirname(ME)) + "/closure_2026_12_28/LTS2_a_halo_joins_only_where_it_is_slow"; sys.path.insert(0, L2); import lts2; from lts2 import swap
HOLD = '''def hold(r, u2, m, H):
    """what a halo holds: bound to its middle by the pull of all that it holds, on spheres; the unbound are taken away until nothing changes. r, u2: distance and speed^2 against the middle; H: height of the place in push and wall (calm charge), 0 for all else"""
    o = np.argsort(r); q = np.maximum(r[o], .3); w = m[o]; e = (.5 * u2 + H)[o]; k = np.ones(len(r), bool)
    for _i in range(60):
        t = w * k; a = t / q; z = k & (e - G * (np.cumsum(t) / q + a.sum() - np.cumsum(a)) < 0)
        if (z == k).all(): break
        k = z
    b = np.empty(len(r), bool); b[o] = k; return b
def bar3(s, hd, Hg, Hc): return np.where((s != 1) & ~hd, 1e30, Hg), np.where((s != 2) & hd, 1e30, Hc)      # H1
'''
OLD = '        if o["old"]: rg = ((u2 < o["line"] ** 2 * math.sqrt(G * A * Ms)) & (np.interp(r, Q_, D1) > D0)).astype(float)\n'
NEW = OLD + '''        if o["join"] == 3:      # H2: a calm bit the galaxy no longer holds is let go where push and wall are nil
            hd = hold(nrm3(x - c), ((v - u) ** 2).sum(1), m, np.r_[np.zeros(NS), np.where(s == 1, Hg, 0.)])[NS:]; LET[1] = float(hd[s == 1].mean()) if (s == 1).any() else 0.; z = (s == 1) & ~hd & (np.interp(r, Q_, D1) < D0 / 2) & (np.abs(Hg) < 1.); cnt[21] += z.sum()
            if z.any(): LET[0] = max(LET[0], float(np.abs(Hg[z]).max())); s[z] = 0
            if not orb: Hg = np.where((s != 1) & ~hd, 1e30, Hg)
'''
CALL = 'bar(s, nrm3(w), np.sqrt(u2), Hg, Hc, o["join"], o["vj"])'
def source(j): return swap(lts2.source(j), ("class Law(Shells):", HOLD + "class Law(Shells):"), (OLD, NEW), (CALL, '(bar3(s, hd, Hg, Hc) if o["join"] == 3 else %s)' % CALL), ("    cen = [None]\n", "    cen = [None]; LET = [0., 1.]\n"), ("away=float(", "let=LET[0], held=LET[1], away=float("), ('p = "%s/%s_%s_%s_%d%s.json" % (BOX,', 'p = "%s/%s_%s_%s_%d%s.json" % (BOX.replace("/lts2", "/lts3"),'))
def load(j, name="lts3"): n = {"__name__": name, "__file__": lts2.__file__}; exec(compile(source(j), "lts1.py + lts2.py + lts3.py" + " + ltsj.py" * j, "exec"), n); return n
if __name__ == "__main__": os.makedirs(os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts3/logs", exist_ok=True); load(sys.argv[2] == "J", "__main__")

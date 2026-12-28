"""GIC3 (FROZEN_CRITERIA.md 83ca849af3): GIC1's galaxies in a cluster when only calm charge breaks calm charge, the cluster's own calm charge counted.   python3 -W ignore -B gic3.py run SET PART | grade      SET: canonical, alt4, alt5
GIC1's program is read, never written; three pieces of it are changed below. Units kpc, km/s, Msun; T in billion years. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
ME = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(ME)); G1 = TOP + "/closure_2026_12_27/GIC1_galaxies_in_clusters_all_rules"; BOX = TOP + "/_external_data/gic3"; os.makedirs(BOX, exist_ok=True); END3 = "GIC3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
import numpy as np; S_ = open(G1 + "/gic1.py").read()
def ch(a, b):
    global S_; assert S_.count(a) == 1, (a, S_.count(a)); S_ = S_.replace(a, b)
ch("        if s.lam:        # partners", "        if s.new:        # only two calm charges meet (GIC3); on alt also not under the limit\n            j = nb[np.arange(len(at)), s.g.integers(0, nb.shape[1], len(at))]; out = ~(calm[at] & calm[j]); lim = calm[at] & calm[j] & (((v[at] - v[j]) ** 2).sum(1) < s.lam * .5 * (s.y[at] + s.y[j])) if s.lam else out & False; s.n['limit'] += int((lim * P).sum()); P = np.where(out | lim, 0., P); nb = j[:, None]\n        elif s.lam:      # partners")
ch("s.lam = lam; s.y = None;", "s.lam = lam; s.new = NEW; s.y = None;")
ch("log=None, sea=True):", "log=None, sea=True, cs=None):")
ch("        if orb and sea: k = np.flatnonzero(calm);", "        if orb and cs is not None: k = np.flatnonzero(calm); b = cs.hit(x, v, k, law.rest, len(k) / (n - NS), 1 - law.rest[k].mean() if len(k) else 1., dt, g, law.y, lam, cnt); calm[b] = False; law.kind[b] = 0; new.append(b)\n        elif orb and sea: k = np.flatnonzero(calm);")
ns = dict(__name__="gic1_for_gic3", __file__=G1 + "/gic1.py", NEW=True); exec(compile(S_, "gic1(gic3)", "exec"), ns)
C, Sea, move, KV, TU, L3, A0, G, GAL, ORB, EDGES, last, like = (ns[k] for k in "C Sea move KV TU L3 A0 G GAL ORB EDGES last like".split())
RR_ = np.array([.05, .15, .25, .35, .45, .6, .85, 1.25]) * 1600.      # GIC2's stored runs, scaled by r200
LOOSE = dict(canonical=(.024, .050, .169, .309, .280, .322, .433, .693), alt5=(.015, .049, .149, .270, .297, .371, .440, .611), alt4=(.022, .040, .165, .288, .275, .347, .463, .605), much=(.023, .084, .149, .214, .291, .323, .375, .520))
class Calm(Sea):
    """the cluster's calm charge: loose (share by radius) and in other galaxies (share gal, as much of it still calm as of this galaxy's own)"""
    def __init__(s, foot, loose, gal=.18, part=1., hot=1.25, still=False):
        super().__init__(C.Cluster()); s.lo, s.gal, s.hot, s.still = part * np.interp(s.r, RR_, loose), part * gal, hot, still; s.line = math.sqrt(math.sqrt(G * A0[foot] * 5e14 / 7)) / 6
        q = s.cold * s.lo * s.rho * 4 * math.pi * s.r ** 2; Mc = np.r_[0., np.cumsum(.5 * (q[1:] + q[:-1]) * np.diff(s.r))]; p = np.where(s.r < 3200., A0[foot] * L3.push(G * Mc / s.r ** 2 / A0[foot], C.D0, C.ETA), 0.); s.dep = np.r_[np.cumsum((.5 * (p[1:] + p[:-1]) * np.diff(s.r))[::-1])[::-1], 0.]      # depth of the push of the loose calm charge, summed out to twice r200
    def hit(s, x, v, k, rest, left, mov, dt, g, y, lam, cnt):
        """one step: who meets the cluster's calm charge; slow ones lose their share at once, those that break are given back"""
        r = np.sqrt((x[k] ** 2).sum(1)); lo, ga = np.interp(r, s.r, s.lo), s.gal * left; P = 1 - np.exp(-KV * s.cold * np.interp(r, s.r, s.rho) * (lo + ga) * dt / TU); h = np.flatnonzero(g.random(len(k)) < P); i, r = k[h], r[h]; L = g.random(len(h)) * (lo[h] + ga) < lo[h]
        u = g.normal(size=(len(h), 3)) * (np.interp(r, s.r, s.sig) * np.where(L, s.hot, 1.))[:, None] * (0. if s.still else 1.); d = v[i] - u; w2 = (d * d).sum(1); fast = w2 >= 810000.; stay = rest[i]; also = np.where(L, (u * u).sum(1) > s.line ** 2, g.random(len(h)) < mov) | s.still; slow = ~fast & ~stay & also
        if lam: slow &= w2 >= lam * np.where(L, .5 * (y[i] + np.interp(r, s.r, s.dep)), y[i])
        z = i[slow]; v[z] -= .075 * d[slow]
        for a, b in (("hit", h), ("sea_broke", i[fast & ~stay]), ("sea_kept", i[fast & stay]), ("sea_slow", z), ("by_loose", i[fast & ~stay & L])): cnt[a] = cnt.get(a, 0) + len(b)
        return i[fast & ~stay]
FOOT = dict(canonical="canonical", alt4="alt", alt5="alt"); LAM = dict(canonical=0., alt4=0., alt5=.2)
def one(st, gn, orb, N=80000, tag="", draw=2, sea="own", calm={}, **k):
    p = "%s/%s_%s_%s_%d%s.json" % (BOX, st, gn, orb, N, tag)
    if os.path.exists(p): return json.load(open(p))
    Ms, Re = GAL[gn]; f = FOOT[st]; C.NC = N; C.RR = [4 / 3 * Re, 10., 30., 100.]; x, v, m, i = C.build(f, Ms, Re, seed=draw); cs = Calm(f, LOOSE[st if sea == "own" else sea], **calm); t = time.time()
    o, c = move(f, x, v, m, ORB[orb], lam=LAM[st], Ms=Ms, seed=draw, cs=cs, log="%s %s %s %d%s" % (st, gn, orb, N, tag), **k); z = dict(foot=f, set=st, gal=gn, orb=orb, N=N, tag=tag, draw=draw, sea=sea, calm=calm, opts=k, out=o, count=c, sec=time.time() - t); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); return z
OR = ("round500", "o1500_300", "o1000_150"); BIGO = ("round500", "o1000_150"); SHARES = (("_c0", 0.), ("_c8", .125), ("_c4", .25), ("_c2", .5))
ROWS = {"_third": ("line of rest a third", dict(line=1 / 3)), "_half": ("half the calm charge in the cluster", dict(calm=dict(part=.5))), "_much": ("0.35 in galaxies", dict(sea="much", calm=dict(gal=.35)))}
def num(st, gn, orb): return 160000 if st == "alt5" and gn == "1e11" else 80000
if __name__ == "__main__" and sys.argv[1] == "run":
    st, part = sys.argv[2], sys.argv[3]
    if part == "alone": [one(st, gn, "alone", num(st, gn, "alone")) for gn in GAL]; st != "alt5" and one(st, "1e11", "alone", 160000)
    if part == "vote": [one(st, gn, o, num(st, gn, o)) for o in OR for gn in GAL]
    if part == "many" and st != "alt5": [one(st, "1e11", o, 160000) for o in BIGO]
    if part == "rows" and st != "alt5": one(st, "1e11", "alone", 80000, "_third", line=1 / 3); [one(st, "1e11", o, 80000, t, **k) for t, (_, k) in ROWS.items() for o in BIGO]
    if part == "few" and st != "alt5": [one(st, "1e11", o, 40000) for o in ("alone",) + BIGO]; [one(st, "1e11", o, 40000, t, calm=dict(part=c)) for t, c in SHARES for o in BIGO]
    print("done %s %s" % (st, part))
MID, LINE = .005, .07; ins = lambda d: abs(d - MID) < LINE
def passed(st):
    """no known answer failed for this set; those that name no set count for all"""
    L = [l for l in open(ME + "/gic3_check.out").read().splitlines() if l[:4] in ("PASS", "FAIL") and (" %s," % st in l or not any(" %s," % q in l for q in FOOT))]; assert len(L) >= 6; return all(l.startswith("PASS") for l in L)
def W(S): return "HOLDS" if all(map(ins, S.values())) else "STRAINED" if all(ins(d) for k, d in S.items() if k[1] != "o1000_150") else "DOES NOT"
if __name__ == "__main__" and sys.argv[1] == "grade":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); J = {}; al = ("stars", "calm", "free"); dd = lambda st, g_, o, N, t="", a="", **k: last(one(st, g_, o, N, t), **k) - last(one(st, g_, "alone", N, a), **k); j30, j100 = (1 + int(np.abs(EDGES - q).argmin()) for q in (30., 100.)); NAME = dict(canonical="canonical", alt5="alt, five rules", alt4="alt, four rules (no speed limit)")
    P("GIC3. Only calm charge breaks calm charge, the cluster's calm charge counted. All mass inside the half-light radius, in the cluster less alone, dex, mean of the last half billion years. Line: -0.065 to +0.075\n")
    for st in ("canonical", "alt5", "alt4"):
        ok = passed(st); V = {(g_, o): dd(st, g_, o, num(st, g_, o)) for g_ in GAL for o in OR}; V80 = dict(V); fr, still = [], True; P("%s%s" % (NAME[st], "" if ok else ": a known answer fails; the numbers stand as information"))
        for (g_, o), d in V80.items():
            N = num(st, g_, o); z, a = one(st, g_, o, N), one(st, g_, "alone", N); l, la = like(z), like(a); r3 = lambda w, j: last(z, w, j) - last(a, w, j); e = z["out"][-1]; T = [next((q["t"] for q in z["out"] if q["left"] < 1 - s), None) for s in (.1, .5, .9)]; c = z["count"]
            P("  %s %-9s %+.4f | stars %+.3f, charge %+.3f | like for like %+.3f, size %.2f | 30 and 100 kpc %+.3f %+.3f | broken %.2f (a tenth, half, nine tenths after %s billion years), %.2f of it by loose charge | share of the charge inside that is broken %.2f" % (g_, o, d, r3(("stars",), 0), r3(("calm", "free"), 0), l[0] - la[0], l[2] / la[2], r3(al, j30), r3(al, j100), 1 - e["left"], ", ".join("-" if q is None else "%.1f" % q for q in T), c.get("by_loose", 0) / max(c["sea_broke"], 1), e["free"][0] / max(e["free"][0] + e["calm"][0], 1)))
        if st != "alt5":
            for o in BIGO: q = [dd(st, "1e11", o, N) for N in (40000, 80000, 160000)]; far = 2 * q[2] - q[1]; V["1e11", o] = q[2]; still &= abs(q[2] - q[1]) < .015; fr += ["%s, endless charges" % o] * (ins(far) != ins(q[2])); P("  1e11 %-9s with 40, 80, 160 thousand charges %+.4f %+.4f %+.4f; endless %+.4f" % (o, *q, far))
            for t, (nm, _) in ROWS.items(): D = {o: dd(st, "1e11", o, 80000, t, "_third" if t == "_third" else "") for o in BIGO}; w2 = W({**V80, **{("1e11", o): d for o, d in D.items()}}); fr += [nm] * (w2 != W(V80)); P("  row %s: round %+.4f, deepest %+.4f: %s, the same runs of the vote %s" % (nm, *D.values(), w2, W(V80)))
            P("  beside, no vote, 40,000 charges, share of that calm charge 0, 1/8, 1/4, 1/2, 1: " + "; ".join("%s %s" % (o, " ".join("%+.3f" % dd(st, "1e11", o, 40000, t) for t in ("_c0", "_c8", "_c4", "_c2", ""))) for o in BIGO))
        fr += ["%s %s near a line" % k for k, d in V.items() if abs(abs(d - MID) - LINE) < .01]; w = W(V); word = "NOT EVALUABLE" if not ok else w if still else "NOT SETTLED"; J[st] = dict(word=word, line=w, fragile=fr, d={"%s %s" % k: d for k, d in V.items()}); P("  the six: %s" % "  ".join("%s %s %+.3f" % (*k, d) for k, d in V.items())); st == "alt4" and J["alt5"]["line"] != w and J["alt5"]["fragile"].append("four rules")
        P("  WORD %s: %s%s\n" % (NAME[st], word, " (by the numbers: %s)" % w if not ok else ", FRAGILE (%s)" % "; ".join(fr) if fr else ", no row turns it"))
    P("alt, five rules, against its row, the four rules: %s and %s" % (J["alt5"]["line"], J["alt4"]["line"])); P(END3); open(ME + "/gic3.out", "w").write("\n".join(LG) + "\n"); json.dump(J, open(ME + "/gic3.json", "w"), indent=1)

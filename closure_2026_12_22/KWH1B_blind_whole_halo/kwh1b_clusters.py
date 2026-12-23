"""KWH1B clusters: statistic A of OFC1's addendum A1 and the count C of OFC2 with CLF3's term inside the cluster (PLAN.md choice 9). Loaders, law, errors are OFC1's, unchanged.
python3 -B kwh1b_clusters.py check | grade | add (add: theta 0.5, DEPARTURES D1). Parts are kept in _external_data/kwh1b.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh1b_halos import *; import json
sys.path.insert(0, os.path.join(UP, "OFC1_clock_in_clusters")); import ofc1_core as K
G, X, NX_ = K.G, arr(K.X), len(K.X); NAMES = K.NAMES; RC = 100.; IC = int((math.log(RC) - K.L[0]) / K.DL); WC = (math.log(RC) - K.L[0]) / K.DL - IC; SEED = 20261223; ND = 300; L = []; BAD = 0
PAGE = ((.8, 6.3), (.8, 10.)); ADD = ((.5, 3.5), (.5, 5.), (.5, 6.3))
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def A_of(c, a0, mu, dr=()):
    """A and edge for every draw at one stiffness; how many edges there are; D and E there"""
    g, Mc = K.cold(c, a0, *dr); fg, fs = (dr[1], dr[2]) if dr else (1., 1.); Mb = np.broadcast_to(c["gas"] * fg + c["star"] * fs, g.shape); g, Mb = arr(g), arr(Mb); Ph = arr(K.integrals(g)[0]); iR = np.flatnonzero((X >= 150 * .9999) & (X <= c["R200"]))[::2].astype(np.int32); n = len(iR); o = [np.zeros((len(g), n)) for _ in range(4)]
    C_.cluster(len(g), NX_, ptr(X), D_(K.DL), ptr(g), ptr(Ph), ptr(Mb), D_(mu / 1e3), D_(a0), D_(G), n, ptr(iR), IC, D_(WC), *[ptr(v) for v in o]); need, needc, MR, Mq = o; lR = np.log(X[iR]); m5 = K.at(Mc, c["R500"])[:, None]
    with np.errstate(all="ignore"):
        ok = MR > 0; x = np.where(ok, np.log(np.maximum(need, 1e-300)) - np.log(np.where(ok, MR, 1)), np.nan); D = np.where(Mq > 0, np.log(np.maximum(Mq, 1e-9)) - np.log(np.maximum(needc, 1e-300)) + x, -5.); E = np.where((X[iR] < c["R500"]) & (m5 > 0) & ok, np.log(np.maximum(m5, 1e-9)) - np.log(np.where(ok, MR, 1)), 0.)
        s = x[:, :-1] * x[:, 1:] <= 0; t = np.where(s, x[:, :-1] / (x[:, :-1] - x[:, 1:]), 0.); t = np.where(np.isfinite(t), t, 0.); f = lambda Y: Y[:, :-1] * (1 - t) + Y[:, 1:] * t; a = np.where(s, np.maximum(np.maximum(f(D), f(E)), 0), np.inf)
    j = np.argmin(a, 1); k = np.arange(len(a)); A = a[k, j]; R = np.exp(lR[j] + t[k, j] * (lR[1] - lR[0])); none = ~np.isfinite(A); de = np.stack([f(D)[k, j], f(E)[k, j]], 1)
    for i in np.flatnonzero(none): v = np.flatnonzero(np.isfinite(x[i])); e = v[0] if abs(x[i, v[0]]) <= abs(x[i, v[-1]]) else v[-1]; A[i] = max(D[i, e], E[i, e], 0); R[i] = math.exp(lR[e]); de[i] = D[i, e], E[i, e]
    return A, R, s.sum(1), de
def plant(c, a0, mu):
    """standing halo of the term round this gas and these stars whose pull at R500 is the measured one. Returns the cluster with the mass a Newtonian observer reads, its edge, that mass at R500 over the measured one"""
    lb = arr(np.log(c["gas"] + c["star"])); M = np.zeros(NX_); tg = K.at(c["M"][None], c["R500"])[0]
    def go(lp): e = C_.plant(NX_, ptr(X), D_(K.DL), ptr(lb), D_(mu / 1e3), D_(a0), D_(G), K.I30, D_(math.exp(lp)), ptr(M)); return math.log(K.at(M[None], c["R500"])[0] / tg), e
    g = np.linspace(math.log(1e5), math.log(3e8), 90); v = np.array([go(t)[0] for t in g]); w = np.flatnonzero((v[:-1] < 0) & (v[1:] >= 0))
    if not len(w): b = g[int(np.argmin(abs(v)))]; d, e = go(b); return dict(c, M=M.copy()), e, math.exp(d)
    a, b = g[w[0]], g[w[0] + 1]
    for _ in range(45): m = .5 * (a + b); a, b = (m, b) if go(m)[0] < 0 else (a, m)
    d, e = go(b); return dict(c, M=M.copy()), e, math.exp(d)
def cluster_part(th, F, mu, i):
    """real A, planted offset and spread of one cluster; kept on disk"""
    p = os.path.join(EXT, f"cl_{th:g}_{F}_{mu:g}_{i:02d}.json")
    if os.path.exists(p): return json.load(open(p))
    C_.setth(D_(th)); a0 = K.A0[F]; c = CL[NAMES[i]]; A, R, n, de = A_of(c, a0, mu); d, e, q = plant(c, a0, mu); o = dict(name=NAMES[i], A=A[0], R=R[0], roots=int(n[0]), D=de[0, 0], E=de[0, 1], pedge=e, pq=q, ok=bool(abs(q - 1) < .01 and 150 < e < c["R200"])); z = A_of(d, a0, mu); o["clean"] = z[0][0]; o["cleanR"] = z[1][0]
    r = [A_of(d, a0, mu, K.draws(d, np.random.default_rng([SEED, i, k]), ND, mode))[0] for k, mode in enumerate(("smooth", "common"))]; o["off"] = max(v.mean() for v in r); o["sd"] = max(v.std() for v in r); o = {k: (float(v) if not isinstance(v, (str, int, bool)) else v) for k, v in o.items()}; json.dump(o, open(p + ".t", "w")); os.replace(p + ".t", p); return o
def count(th, F, mu, common=.2):
    Z = [cluster_part(th, F, mu, i) for i in range(12)]; ok = np.array([z["ok"] for z in Z]); f = lambda k: np.where(ok, [z[k] for z in Z], np.mean([z[k] for z in Z if z["ok"]]) if ok.any() else np.nan); A = np.array([z["A"] for z in Z]); off, sd = f("off"), f("sd"); e = math.sqrt((sd ** 2).sum() / 144 + common ** 2); m = float((A - off).mean()); return dict(C=max(m / e, 0.), A=float(A.mean()), off=float(off.mean()), err=e, nok=int(ok.sum()), Z=Z)
def planted_check(sets):
    s = []; tot = bad = 0
    for th, mu in sets:
        C_.setth(D_(th))
        for F in FT:
            for n in NAMES:
                d, e, q = plant(CL[n], K.A0[F], mu); tot += 1
                if abs(q - 1) < .01 and 150 < e < CL[n]["R200"]: a, r, k, de = A_of(d, K.A0[F], mu); s.append((a[0], r[0] / e - 1))
                else: bad += 1
    s = np.array(s).reshape(-1, 2); P(f"     {tot - bad} of {tot} planted halos reach the measured pull at R500 and end between 150 kpc and R200; edge found over true edge, largest departure {np.abs(s[:, 1]).max():.4f}"); ck(np.abs(s[:, 0]).max() < .03, f"(g) planted halos of the term, theta and mu {sets}, no errors: largest A {np.abs(s[:, 0]).max():.4f}")
if __name__ == "__main__":
    mode = sys.argv[1]; CL = K.load()
    if mode == "check":
        sys.path.insert(0, os.path.join(UP, "OFC2_one_clock_joint_count")); import ofc2_core as O2; P("KWH1B clusters, known answers"); C_.setth(D_(0.)); w = 0
        for F in FT:
            for n in ("A1795", "A2142", "A85", "RXC1825"):
                c = CL[n]; g, Mc = K.cold(c, K.A0[F]); T_ = O2.tables(g, Mc, 1.0, c["R500"], c["R200"]); t = []
                for mu in (4.2, 6.3, 10.): a, r = O2.A_at(T_, math.log(O2.P_of(mu))); b, s, k, _ = A_of(c, K.A0[F], mu); w = max(w, abs(a[0] - b[0])); t.append(f"mu {mu:g}: {b[0]:.3f} at {s[0]:.0f} kpc (OFC2 {a[0]:.3f} at {r[0]:.0f})")
                P(f"     theta 0, {F} {n}: " + "; ".join(t))
        ck(w < .03, f"(g) theta 0 returns OFC2's A for four clusters at three stiffnesses: largest difference {w:.4f}")
        for mu, z in ((6.3, 3.60), (10., 5.93)): Z = count(0., "canonical", mu); P(f"     theta 0, canonical mu {mu:g}: C {Z['C']:.2f} (mean A {Z['A']:.3f}, offset {Z['off']:.3f}, error {Z['err']:.3f}, planted halos usable {Z['nok']}); OFC2's main program {z:.2f}")
        planted_check(PAGE); planted_check(ADD)
        P("ALL PASS" if not BAD else f"{BAD} FAIL"); P(END); open(os.path.join(HERE, "kwh1b_clusters_check.out"), "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
    assert "ALL PASS" in open(os.path.join(HERE, "kwh1b_clusters_check.out")).read(); SETS = PAGE if mode == "grade" else ADD; J = {}
    P(f"KWH1B clusters: statistic A and count C with the term, {'the page own settings' if mode == 'grade' else 'the addition of DEPARTURES D1'}; footings apart, never pooled")
    for F in FT:
        for th, mu in SETS:
            Z = count(th, F, mu); z3 = count(th, F, mu, .3); J[f"{F}|{th:g}|{mu:g}"] = dict(Z, C3=z3["C"]); P(f"\n{F} theta {th:g} mu {mu:g}: C {Z['C']:.2f} | mean A {Z['A']:.3f}, offset {Z['off']:.3f}, error {Z['err']:.3f} | with a common error of 0.3: {z3['C']:.2f} | planted halos usable {Z['nok']} of 12"); P("   A (D, E) at edge; planted: offset, spread, edge")
            for z in Z["Z"]: P(f"   {z['name']:8s} {z['A']:.3f} ({z['D']:.2f}, {z['E']:.2f}) at {z['R']:5.0f} kpc{'' if z['roots'] else ', NO EDGE, nearer end taken'}{' (' + str(z['roots']) + ' edges)' if z['roots'] > 1 else ''}; {z['off']:.3f}, {z['sd']:.3f}, {z['pedge']:.0f} kpc{'' if z['ok'] else ' NOT USABLE, mass over target %.3f' % z['pq']}")
    nm = "kwh1b_clusters" if mode == "grade" else "kwh1b_clusters_add"; json.dump(J, open(os.path.join(HERE, nm + ".json"), "w"), indent=0); P(); P(END); open(os.path.join(HERE, nm + ".out"), "w").write("\n".join(L) + "\n")

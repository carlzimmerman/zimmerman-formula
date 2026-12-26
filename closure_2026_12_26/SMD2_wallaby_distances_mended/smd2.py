"""SMD2: SMD1's reading again with WALLABY's distances mended. SMD1's line, made-up skies and words, unchanged; only distances and what hangs on them move.
nice python3 -W ignore -B smd2.py check | power Q1|Q2|J      made-up speeds only
nice python3 -W ignore -B smd2.py run canonical|alt Q1|Q2|J      the reading; stops unless the rules, tables and programs are committed and unchanged
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, json, subprocess; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
H = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.join(H, "..", "SMD1_the_lag_in_small_discs"); sys.path.insert(0, OLD); import smd1 as S; np, L10 = S.np, S.L10
TWICE = "WALLABY J130314-172514"; T = {r["name"]: r for r in csv.DictReader(open(os.path.join(H, "smd2_distances.csv")))}; O = {r["name"]: r for r in csv.DictReader(open(os.path.join(H, "smd2_others.csv")))}
def move(D, new, e):
    """distances to `new` (nan: stay). At fixed sky: masses go as D^2, lengths as D, squared speeds asked for (mass over length) as D"""
    D = dict(D); d = np.where(np.isfinite(new), L10(new / D["D"]), 0.); f = 10 ** d
    for k in ("log_m", "log_ms", "log_mg"): D[k] = D[k] + 2 * d
    for k in ("D", "Rd", "r_last", "beam", "v2_stars", "v2_gas"): D[k] = D[k] * f
    D["eD"] = np.where(np.isfinite(new), e, D["eD"]); return D
def mend(D, way="used", others=False):
    n = D["name"]; new = np.full(len(n), np.nan); e = np.zeros(len(n)); D = dict(D); D["D"] = np.array([float(T[a]["D_table"]) if a in T else b for a, b in zip(n, D["D"])])
    for i, a in enumerate(n):
        if a in T: new[i], e[i] = float(T[a]["D_" + way]), float(T[a]["eD_used"]) if way == "used" else .28 if float(T[a]["v_sun"]) < 2000 else .14
        elif others and a in O: new[i], e[i] = float(O[a]["D_measured"]), max(.05, .4605 * float(O[a]["error_mag"]))
    return move(D, new, e)
def fresh(V=True):
    D = S.load()
    if V: Q = {r["name"]: r for r in csv.DictReader(open(os.path.join(S.REPO, "_external_data", "smd1", "speeds.csv")))}; D["V"], D["eV"] = (np.array([float(Q[n][k]) for n in D["name"]]) for k in ("V", "eV"))
    return S.cut(D, D["name"] != TWICE)
def sample(which, D, B, way="used", others=False, by=None):
    """`by`: the table whose masses and lengths choose the discs (default: the mended one)"""
    m = lambda X: X if way == "table" else mend(X, way, others); hi = 12. if which == "Q2" else S.CUT; E = m(D); A = S.cut(E, S.pick(D if by == "old" else E, hi=hi))
    if which != "J": return A
    G = m(B); return S.join(A, S.cut(G, S.pick(B if by == "old" else G, reach=0)))
def ways(which, D, B):
    E = sample(which, D, B); W = {t: (S.cut(e, k), o) for t, (e, k, o) in S.rows(E).items() if k.sum() >= 15 and (k.sum() < len(k) or o or e is not E)}
    W["distances by Mould's infall"] = (sample(which, D, B, "infall"), {}); W["distances by the 2M++ streams"] = (sample(which, D, B, "map150"), {}); W["speed over H alone, no measured distance"] = (sample(which, D, B, "lg"), {}); W["measured distances in the other surveys too"] = (sample(which, D, B, others=True), {}); W["the same discs as before the mending"] = (sample(which, D, B, by="old"), {}); return E, W
def name(r):
    if r["word"] == "NEITHER" and r["law"] <= -2 and r["lag"] <= -2: r["word"] = "STEEPER THAN THE LAG"
    return r
SEEN = ("LAG SHOWS", "STEEPER THAN THE LAG"); same = lambda a, b: a == b or a in SEEN and b in SEEN
def run():
    f, w = ARG[1:3]; q = lambda *a: subprocess.run(["git", "-C", H, *a], capture_output=True, text=True).stdout.strip(); need = ["FROZEN_CRITERIA.md", "smd2.py", "smd2_distances.csv", "smd2_others.csv"]; assert all(q("log", "-1", "--format=%h", "--", n) for n in need) and not q("status", "--porcelain", "--", *need), "rules, tables or program not committed: nothing is read"
    D, B = fresh(), S.before(); E, W = ways(w, D, B); out = {}; rng = np.random.default_rng(20261227 + len(E["x"])); print("[%s %s]" % (w, f))
    say = lambda t, r: print("  %-48s n %3d  slope %+.3f +- %.3f  from the law %+.1f, from the lag %+.1f  %-20s own scatter %.2f, level %+.3f" % (t, r["n"], r["slope"], r["err"], r["law"], r["lag"], r["word"], r["own"], r["level"]), flush=True); m = name(S.read(E, f, rng, M=1000)); say("MAIN", m)
    y = L10(np.maximum(E["V"], 1.)) - S.base(E, f); b = [(lambda i: S.fit(S.cut(E, i), y[i], np.maximum(E["V"][i], 5.), f)[0])(rng.integers(0, len(y), len(y))) for _ in range(400)]; m["redrawn"] = float(np.std(b)); print("  discs drawn anew: slope scatters by %.3f (information)" % m["redrawn"])
    o = sample(w, D, B, "table"); say("not counted: distances as SMD1 had them", name(S.read(o, f, np.random.default_rng(1), M=400)))
    for t, (e, k) in W.items(): out[t] = name(S.read(e, f, rng, k)); say(t, out[t])
    for t, lo, hi in (("not counted: below 1e9", 8., 9.), ("not counted: 1e9 to 5e9", 9., S.CUT)):
        k = S.pick(E, lo, hi, reach=0)
        if k.sum() > 12: say(t, name(S.read(S.cut(E, k), f, rng)))
    bad = [t for t in out if not same(out[t]["word"], m["word"])]; print("  WORD %s %s: %s%s" % (w, f, m["word"], ", FRAGILE, %d of %d ways (%s)" % (len(bad), len(out), "; ".join(bad)) if bad else ", not fragile")); json.dump(dict(main=m, ways=out, fragile=bad), open(os.path.join(H, "smd2_%s_%s.json" % (w, f)), "w"), indent=1, default=float)
def power():
    w = ARG[1]; D, B = fresh(False), S.before(); D["eV"] = np.maximum(.05 * 10 ** S.base(D, "canonical"), 4.); D["V"] = D["eV"] * 0; E = sample(w, D, B); o = sample(w, D, B, "table"); rng = np.random.default_rng(7)
    for t, e in (("mended", E), ("as before", o)):
        near = np.array([n in T and float(T[n]["v_sun"]) < 2000 for n in e["name"]]); print("%s, %s: %d discs, of them WALLABY %d (near: %d); 1e8 to 1e9 suns %d; gas share 5/50/95 %s" % (w, t, len(e["x"]), sum(n in T for n in e["name"]), near.sum(), (e["log_m"] < 9).sum(), np.round(np.percentile(e["x"], (5, 50, 95)), 2)))
        for f in S.FOOT[: 2 if t == "mended" else 1]: c = S.calib(e, f, rng, M=400); q = [[S.word(b, c)[0] for b in z] for z in c]; print("   %s: law true %+.3f +- %.3f, lag true %+.3f +- %.3f; words if law true %s; if lag true %s" % (f, c[0].mean(), c[0].std() * S.PAD, c[1].mean(), c[1].std() * S.PAD, *[{a: round(z.count(a) / len(z), 2) for a in sorted(set(z))} for z in q]))
def check():
    """made-up speeds only: (1) the scaling against SMD1's own store with the distance put in by hand, (2) a wrong distance makes a false lag and the mending takes it out, (3) mending to the table's own distance changes nothing"""
    D = fresh(False); D["eV"] = np.maximum(.05 * 10 ** S.base(D, "canonical"), 4.); E = mend(D); n = {a: i for i, a in enumerate(D["name"])}
    import smd1_store as R; F = R.DG.Field(out=50., dr=.03, dz=.006, qr=1.1, qz=1.12, nr=50, nz=5); worst = np.zeros(4)
    for g in R.wallaby():
        if g["name"] == TWICE: continue
        i = n[g["name"]]; f = E["D"][i] / float(T[g["name"]]["D_table"]); hr, hs = g["prof"]; h = dict(g, Rd=g["Rd"] * f, r=g["r"] * f, prof=(hr * f, hs), log_ms=g["log_ms"] + 2 * np.log10(f), log_mg=g["log_mg"] + 2 * np.log10(f)); st, gs, sh = R.dress(h, F); worst = np.maximum(worst, [abs(L10(st / E["v2_stars"][i])), abs(L10(gs / E["v2_gas"][i])), abs(sh[0] - E["shape_canonical"][i]), abs(sh[1] - E["shape_alt"][i])])
    print("(the gas layer is taken 0.1 kpc thick at any distance, so its pull does not scale exactly) scaled against worked out anew, largest difference: stars %.4f dex, gas %.4f dex, the full equation's step %.4f / %.4f dex" % tuple(worst)); assert worst[0] < .003 and worst[1] < .010 and worst[2:].max() < .004
    k = S.pick(E, hi=12.); rng = np.random.default_rng(3); a, b = [], []
    for _ in range(200):
        v = 10 ** (S.base(E, "canonical") + rng.normal(0, .05, len(k))); a.append(S.fit(S.cut(D, k), (L10(v) - S.base(D, "canonical"))[k], v[k], "canonical")[0]); b.append(S.fit(S.cut(E, k), (L10(v) - S.base(E, "canonical"))[k], v[k], "canonical")[0])
    print("law true at the mended distances: read with SMD1's distances %+.3f, read with the mended ones %+.3f (scatter %.3f). The first is what the wrong distances alone would make" % (np.mean(a), np.mean(b), np.std(b))); assert abs(np.mean(b)) < .01
    Z = mend(D, "table"); assert all(np.allclose(Z[q], D[q], rtol=2e-3, atol=2e-3) for q in ("log_m", "r_last", "v2_stars", "v2_gas")); print("CHECKS PASS")
if __name__ == "__main__": dict(run=run, power=power, check=check)[ARG[0]]()

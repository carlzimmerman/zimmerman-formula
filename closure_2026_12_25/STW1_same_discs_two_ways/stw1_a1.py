"""STW1 addendum A1, first program. Rules: ADDENDUM_A1.md, committed alone before this file.
    nice -n 5 python3 -B -W ignore stw1_a1.py check                 the known answers (a) and (b); no real a0
    nice -n 5 python3 -B -W ignore stw1_a1.py lists                 PLG1's list of discs with the errors put right, and with one at a time -> _external_data/stw1 (outside git)
    nice -n 5 python3 -B -W ignore stw1_a1.py fresh                 test 1: FASHI's discs that PLG1 did not use, F1 to F4
    nice -n 5 python3 -B -W ignore stw1_a1.py rows                  test 1, the rows
    nice -n 5 python3 -B -W ignore stw1_a1.py twelve LIGHT FROM TO  PLG1's own twelve rows on the corrected list (not asked for by the page)
    nice -n 5 python3 -B -W ignore stw1_a1.py part LIST [LIGHT]     test 2: PLG1's own part A, its source as it stands with the path of the list exchanged. LIST: same, all, light, survey, speed, cut12; LIGHT: nothing (as frozen) or _both (three times the light)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import json, math, os, sys, types; sys.dont_write_bytecode = True; MOD = {}
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd, stw1 as T; from scipy.special import erf; from scipy.spatial import cKDTree
say = T.say; EXT = T.EXT; KM = 299792.458; KT = json.load(open(os.path.join(HERE, "stw1_kcor_tables.json"))); SL = dict(radio=T.NUM["star_light"]["c1"], desi=1.097); STORE = os.path.join(EXT, "stw1")

# ------------------------------------------------------------------ the recipe
def kc(name, z, c): return sum(KT[name][i][j] * z ** i * c ** j for i in range(6) for j in range(4))
def shift(z, c, kind, sets=(("g_tab4", "r_tab5"), ("g_tab13", "r_tab14"))):
    """change of log star mass by the shifted bands: mean over the sets of tables"""
    c = np.clip(c, 0, 1.1); return np.mean([-SL[kind] * (kc(g, z, c) - kc(r, z, c)) + .4 * kc(r, z, c) for g, r in sets], 0)
def found(S, W, f):
    """FASHI's paper: share of lines found; S in Jy km/s, W in km/s, f = noise in one beam, mJy"""
    w = np.log10(W); s = .935 - .649 * w + .167 * w * w; l = .586 - 1.670 * w + .582 * w * w + f - .362 - np.log10(10 ** (.775 * (f - .447)) + 10 ** (-1.485 * (f - .447))); return .5 * (1 + erf((np.log10(S) - l) / s))
def usual(V):
    """usual log speed for a star mass and hydrogen mass: a smooth second-order surface, least absolute misses"""
    m, h = V["ms"] - 9.8, V["hi"] - 9.5; A = np.stack([np.ones(len(m)), m, h, m * m, h * h, m * h], 1); y = V["lv"]; w = np.ones(len(y))
    for _ in range(30): p = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; w = 1 / np.maximum(abs(y - A @ p), .01)
    return A @ p
def safe(V, limit=8., up=.2): return V["snr"] * np.sqrt(V["W"] / (2 * 10 ** (usual(V) + up) * np.sin(np.radians(V["tilt"])))) >= limit
def middle(x, w): o = np.argsort(x); c = np.cumsum(w[o]); return x[o][np.searchsorted(c, .5 * c[-1])]
def level(y, gn, w):
    lo, hi = -13.5, -7.5
    for _ in range(34):
        q = (lo + hi) / 2
        if middle(y - T.law(gn, q), w) > 0: lo = q
        else: hi = q
    return (lo + hi) / 2
pulls = lambda V: (2 * V["lv"] - np.log10(V["r"]), V["own"] / V["r"])
def slopes(V, k, w, xs, g, n=200):
    """log a0 of the discs k with weights w, and the slopes of each disc's own log a0 on xs: least absolute misses, errors from redraws"""
    y, gn = pulls(V); la = level(y[k], gn[k], w[k]); e = .01; r = np.clip((y - T.law(gn, la)) / ((T.law(gn, la + e) - T.law(gn, la - e)) / (2 * e)), -1.5, 1.5); i = np.flatnonzero(k); M = np.stack([np.ones(len(r))] + [x - np.median(x[k]) for x in xs], 1)
    def fit(i):
        u = np.ones(len(i))
        for _ in range(25): t = u * w[i]; p = np.linalg.lstsq(M[i] * np.sqrt(t)[:, None], r[i] * np.sqrt(t), rcond=None)[0]; u = 1 / np.maximum(abs(r[i] - M[i] @ p), .03)
        return p[1:]
    J = [g.choice(i, len(i)) for _ in range(n)]; return la, np.std([level(y[j], gn[j], w[j]) for j in J[:60]], ddof=1), fit(i), np.std([fit(j) for j in J], 0, ddof=1)

# ------------------------------------------------------------------ the radio discs
def radio(new=True, tel="F", light=True, H=74., sets=None, other=70.):
    """arrays of the radio discs that PLG1 did not use (new) or used; star masses corrected (light); FASHI's distances moved from H to 67.4, the others from 70 (other)"""
    A = pd.read_pickle(os.path.join(EXT, "lsp1", "radio_all.pkl")); S = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); S = S[S.kind == "radio"]; D = (A[~A.k.isin(S.k)] if new else A[A.k.isin(S.k)]).drop_duplicates("k"); D = D[D.tel.isin(list(tel)) & (D.D >= 30)].reset_index(drop=True); gr = D.gr.values.astype(float); z = D.cz.values.astype(float) / KM
    d = shift(z, gr, "radio", *([sets] if sets else [])) if light else np.zeros(len(D)); ms, hi, W = D.lms.values.astype(float) + d, D.lmhi.values.astype(float), D.W.values.astype(float); inc = D.inc.values.astype(float); s = np.where(D.tel == "F", H, other) / T.H0; _, x = T.B.mbx(ms, hi); w = np.log10(W / (2 * np.sin(np.radians(inc))) / 150.); lv = np.empty(len(D))
    for t, r in (("F", T.NUM["width_fashi"]), ("A", T.NUM["width_alfalfa"]), ("C", dict(p0=0., p1=1.))): k = (D.tel == t).values; lv[k] = r["p0"] + r["p1"] * w[k]
    lv += math.log10(150.) + T.NUM["lean"] * x; f = catalogue(); i = pd.to_numeric(D.id, errors="coerce").where(D.tel == "F"); C = f.completeness.reindex(i.values).values; C = np.where((D.tel == "F").values, C, 1.); assert np.isfinite(C).all()
    r = T.ringof(hi) * s; own = T.G * (1.12 * 10 ** ms + 1.28 * 1.33 * 10 ** hi) / T.ringof(hi) * s; l = 2 * np.log10(s); return dict(list_ms=ms, ms=ms + l, hi=hi + l, r=r, own=own, lv=lv, tilt=inc, snr=D.snr.values.astype(float), W=W, D=D.D.values * s, gr=gr, wt=1 / np.maximum(C, .05), z=z, k=D.k.values, tel=D.tel.values)
_F = {}
def catalogue():
    if not _F: _F["f"] = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv")).set_index("fashi_id")
    return _F["f"]
in_range = lambda V: (V["list_ms"] >= 9.3) & (V["list_ms"] < 11.2)
def curves(light=True):
    """STW1's discs with a curve; atlas light corrected at their own redshift"""
    _, Q, *_ = T.discs()
    if light:
        for q in Q: q["r0"] = q["r0"] - float(shift(np.array([q["D"] * T.H0 / KM]), np.array([q["gr"]]), "radio")[0]) / .4
    return Q
def alike(Q, V, k, w, g, n=60, draws=300):
    """STW1's three numbers with look-alikes among the discs k, weighted"""
    c, l, N, K = T.table(Q, V, n=n, ok=k); f = lambda t: T.a0(2 * t[:, 2] - np.log10(t[:, 0]), t[:, 1] / t[:, 0]); y, gn = pulls(V); m = lambda i: np.array([f(c[i]), f(l[i]), level(y[N[i].ravel()], gn[N[i].ravel()], w[N[i].ravel()])]); d = lambda a: np.array([a[..., 0] - a[..., 2], a[..., 0] - a[..., 1], a[..., 1] - a[..., 2]]); v = m(np.arange(len(K))); e = np.array([m(g.integers(0, len(K), len(K))) for _ in range(draws)]); return len(K), 10 ** (v + 10), d(v), d(e).std(1, ddof=1), float(np.median(V["D"][N])), float(np.median([q["D"] for q in K]))

# ------------------------------------------------------------------ checks
def check():
    f = catalogue(); d = found(f.S_bf.values / 1000, f.W_50.values, f.rms_beam.values) - f.completeness.values; q = np.nanpercentile(abs(d), 90); ok = q < .02; say(f"{'PASS' if ok else 'FAIL'} (b) FASHI's listed share of lines found against its paper's formula: middle difference {np.nanmedian(d):+.4f}, 9 of 10 within {q:.4f}")
    V0 = radio(new=False); i0 = pd.read_pickle(os.path.join(EXT, "lsp1", "radio_all.pkl")).drop_duplicates("k").set_index("k").reindex(V0["k"]); m = f.reindex(pd.to_numeric(i0.id).values); S0, rb = m.S_bf.values / 1000, m.rms_beam.values; a = math.log10(.8e-10)
    for sc in (.05, .08):
        R = []
        for s in range(4):
            g = np.random.default_rng(100 + s); j = g.integers(0, len(S0), 40000); up = 10 ** g.uniform(-.5, .1, len(j)); M = {q: V0[q][j] for q in ("ms", "hi", "r", "own", "tilt")}; M["D"] = V0["D"][j] / np.sqrt(up); off = g.normal(0, sc, len(j)) - np.where(g.random(len(j)) < .1, abs(g.normal(0, .15, len(j))), 0); M["lv"] = .5 * (T.law(M["own"] / M["r"], a) + np.log10(M["r"])) + off; M["W"] = 2 * 10 ** M["lv"] * np.sin(np.radians(M["tilt"])); C = found(S0[j] * up, M["W"], rb[j]); M["snr"] = V0["snr"][j] * up * np.sqrt(V0["W"][j] / M["W"]); k = (g.random(len(j)) < C) & (M["snr"] >= 8)
            y, gn = pulls(M); base = level(y, gn, np.ones(len(j))); ld = np.log10(M["D"] / 100); b0 = slopes(M, np.ones(len(j), bool), np.ones(len(j)), [M["ms"], M["hi"], ld], g, 2)[2][2]; M = {q: v[k] for q, v in M.items()}; w = 1 / np.maximum(C[k], .05); al = np.ones(k.sum(), bool); xs = [M["ms"], M["hi"], ld[k]]; p, q = slopes(M, al, np.ones(k.sum()), xs, g, 2), slopes(M, safe(M), w, xs, g, 2); R.append((p[0] - base, p[2][2] - b0, q[0] - base, q[2][2] - b0, k.mean()))
        r = np.mean(R, 0); good = abs(r[2]) < .03 and abs(r[3]) < .05; ok &= good; say(f"{'PASS' if good else 'FAIL'} (a) made-up surveys, one a0, scatter {sc} dex in speed and a slow tail, {r[4]:.2f} of the discs found. Against all discs, found or not: as found a0 {r[0]:+.3f} dex, slope with distance {r[1]:+.3f}; after the recipe {r[2]:+.3f} and {r[3]:+.3f}")
    say("KNOWN ANSWERS (a), (b): " + ("PASS" if ok else "NOT PASSED")); T.save("a1_check"); return ok

# ------------------------------------------------------------------ test 1
def fall(t, V, k, w, g, n=200): la, ea, p, e = slopes(V, k, w, [V["ms"], V["hi"], np.log10(V["D"] / 100)], g, n); say(f"   {t:46s} {k.sum():6d} discs: a0 {10 ** (la + 10):.3f} ({ea:.3f}); slope of log a0 on star mass {p[0]:+.3f} +- {e[0]:.3f}, hydrogen {p[1]:+.3f} +- {e[1]:.3f}, distance {p[2]:+.3f} +- {e[2]:.3f}"); return la, p[2], e[2]
def fresh():
    g = np.random.default_rng(2612); V = radio(); R = radio(light=False); k = in_range(V); one = np.ones(len(k)); sf = safe(V); J = {}; say(f"STW1 A1, test 1: FASHI's discs that PLG1 did not use: {len(k)} at 30 Mpc and more, {k.sum()} with star mass 9.3 to 11.2, {(k & sf).sum()} after the width-blind cut; a0 in 1e-10 (error in dex)")
    a, b = fall("as found", R, k, one, g), fall("after the recipe", V, k & sf, V["wt"], g); f1 = a[1] < -.15 and a[1] < -3 * a[2]; f2 = "EXPLAINED" if abs(b[1]) <= .10 or abs(b[1]) <= 2 * b[2] else "NOT EXPLAINED" if abs(b[1]) > .5 * abs(a[1]) else "PARTLY"; J.update(F1=[a[1], a[2], bool(f1)], F2=[b[1], b[2], f2], F3=b[0] - a[0])
    say(f"\nF1 the fall as found {a[1]:+.3f} +- {a[2]:.3f}: " + ("THERE" if f1 else "NOT THERE")); say(f"F2 after the recipe {b[1]:+.3f} +- {b[2]:.3f}: {f2}"); say(f"F3 a0 after the recipe less a0 as found: {b[0] - a[0]:+.3f} dex")
    Q = curves(); n, u, d, e, dn, dc = alike(Q, V, k & sf, V["wt"], g); w = "GONE" if d[2] < 2 * e[2] or d[2] < .05 else "HALVED" if d[2] < .07 else "STANDS"; J["F4"] = [d.tolist(), e.tolist(), w]; say(f"F4 {n} discs with curves (middle {dc:.0f} Mpc), look-alikes among the new ones (middle {dn:.0f}): a0 C {u[0]:.3f} W {u[1]:.3f} N {u[2]:.3f} | whole {d[0]:+.3f} +- {e[0]:.3f}, reading {d[1]:+.3f} +- {e[1]:.3f}, discs {d[2]:+.3f} +- {e[2]:.3f}: {w}")
    n, u, d, e, dn, dc = alike(curves(False), R, k, one, g); say(f"   the same as found, no recipe (look-alikes middle {dn:.0f} Mpc): N {u[2]:.3f} | whole {d[0]:+.3f} +- {e[0]:.3f}, discs {d[2]:+.3f} +- {e[2]:.3f}"); J["F4 as found"] = [d.tolist(), e.tolist()]
    say("by distance, a0 as found and after the recipe:"); E = [30, 60, 90, 130, 180, 400]
    for lo, hi in zip(E[:-1], E[1:]):
        o = []
        for U, q, w in ((R, k, one), (V, k & sf, V["wt"])): j = np.flatnonzero(q & (U["D"] >= lo) & (U["D"] < hi)); y, gn = pulls(U); o.append((len(j), 10 ** (level(y[j], gn[j], w[j]) + 10)))
        say(f"   {lo:3d} to {hi:3d} Mpc: {o[0][0]:5d} discs {o[0][1]:.3f}; {o[1][0]:5d} discs {o[1][1]:.3f}")
    T.save("a1_fresh", J)
def rows():
    g = np.random.default_rng(2613); V = radio(); R = radio(light=False); k = in_range(V); one = np.ones(len(k)); sf = safe(V); Q = curves(); J = {}; say("STW1 A1, test 1, rows, no vote (100 redraws)")
    def both(t, U, q, w, Q=Q): r = fall(t, U, q, w, g, 100); n, u, d, e, *_ = alike(Q, U, q, w, g, draws=150); say(f"{'':49s} look-alikes N {u[2]:.3f}: whole {d[0]:+.3f} +- {e[0]:.3f}, discs {d[2]:+.3f} +- {e[2]:.3f} ({n} discs with curves)"); J[t] = [r[0], r[1], r[2], d.tolist(), e.tolist()]
    both("star masses corrected, nothing else", V, k, one); both("weights and cut, star masses as listed", R, k & safe(R), V["wt"], curves(False)); both("cut at 12", V, k & safe(V, 12.), V["wt"])
    for t, s in (("tables 4 and 5 alone", (("g_tab4", "r_tab5"),)), ("tables 13 and 14 alone", (("g_tab13", "r_tab14"),))): U = radio(sets=s); both(t, U, in_range(U) & safe(U), U["wt"])
    c0 = V["gr"] - (kc("g_tab13", V["z"], V["gr"]) - kc("r_tab14", V["z"], V["gr"])); both("bluer than 0.65 in g-r", V, k & sf & (c0 < .65), V["wt"]); U = radio(H=70.); both("FASHI's distances taken as on 70", U, in_range(U) & safe(U), U["wt"]); U = radio(tel="AC"); fall("discs of other catalogues, cut only", U, in_range(U) & safe(U), U["wt"], g, 100); U0 = radio(tel="AC", light=False); fall("   the same as found", U0, in_range(U), np.ones(len(U["ms"])), g, 100); U = radio(new=False); U0 = radio(new=False, light=False); both("PLG1's own FASHI discs after the recipe", U, in_range(U) & safe(U), U["wt"]); both("   the same as found", U0, in_range(U), np.ones(len(U["ms"])), curves(False)); T.save("a1_rows", J)

# ------------------------------------------------------------------ PLG1's list with the errors put right
def lists():
    sys.path[:0] = [os.path.join(T.TOP, "closure_2026_12_23", "OPC1_optical_discs_in_crowds"), os.path.join(T.TOP, "closure_2026_12_23", "LSP1_light_against_spin")]; import opc1_lib as OB, opc1_law as OL; from astropy.io import fits
    os.makedirs(STORE, exist_ok=True); S = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); R, O0 = S[S.kind == "radio"].reset_index(drop=True), S[S.kind != "radio"].reset_index(drop=True); allk = pd.read_pickle(os.path.join(EXT, "lsp1", "radio_all.pkl")).k
    z_ = np.load(os.path.join(EXT, "opc1", "discs.npz")); O = pd.DataFrame({k: z_[k] for k in z_.files if len(z_[k]) == 7748}); at = T.B.atlas(); O["k"] = O.sga_id.astype(int).map(dict(zip(at.sga_id.values, range(len(at))))); O["lms"], O["c"] = OB.mstar(O.g_mag_sb26, O.r_mag_sb26, O.ebv, O.D, O.z); O["rk"] = O.Ras * O.D / (1 + O.z) / 206.265; O["h"] = O.r_sma50 * O.D / (1 + O.z) / 206.265 / 1.678; O["lvo"] = np.log10(O.V.where(O.V > 0, 1.)); O["kind"] = "optical"
    c = fits.open(os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; q = {k: np.array(c[n]).astype(float) for k, n in dict(ra="RA", de="DEC", z="Z", lm="LOGMSTAR", q="QUIESCENT", fl="Z_ASSIGNED_FLAG").items()}; j = np.flatnonzero((q["fl"] == 0) & (q["z"] < .13)); s, i = cKDTree(T.B.unit(q["ra"][j], q["de"][j])).query(T.B.unit(O.ra, O.dec)); i = j[i]; ok = (s < 5 / 206265) & (abs(q["z"][i] * KM - O.z.values * KM) < 400); O = O[ok].copy(); O["row"], O["lmd"], O["quiet"] = i[ok], q["lm"][i[ok]], q["q"][i[ok]]
    O = O[(O.quiet == 0) & np.isfinite(O.lms) & (O.lms > 8.5) & (O.lms < 11.5) & (O.inc >= 45) & (O.h > 0) & (O.D > 30) & ~O.k.isin(allk)].drop_duplicates("row").reset_index(drop=True); O["cut"] = O.eV < .15 * O.V; a = O[O.cut].set_index("k").reindex(O0.k); say(f"DESI's half made again: {len(O)} discs without the cut on speed, {O.cut.sum()} with it; PLG1's {len(O0)}: found {a.lms.notna().sum()}, star mass, ring and speed the same to {np.nanmax(abs(a.lms.values - O0.lms.values)):.1e}, {np.nanmax(abs(a.rk.values - O0.rk.values)):.1e}, {np.nanmax(abs(a.lvo.values - O0.lvo.values)):.1e}")
    V, U = radio(new=False, tel="FAC"), radio(new=False, tel="FAC", light=False); assert (V["k"] == U["k"]).all(); u = pd.DataFrame(dict(k=V["k"], ms1=V["list_ms"], w=V["wt"], s8=safe(V), s8u=safe(U), s12=safe(V, 12.))).set_index("k"); assert R.k.isin(u.index).all(); u = u.reindex(R.k); say(f"radio half: {len(R)} discs, {int(u.s8.sum())} after the cut at 8, {int(u.s12.sum())} at 12; star masses change by {np.median(u.ms1.values - R.lms.values):+.3f} in the middle, DESI's by {np.median(shift(O.z.values, O.c.values, 'desi')):+.3f}")
    def make(name, light, survey, speed, cut="s8"):
        r = R.copy(); o = O[slice(None) if speed else O.cut].copy()
        if light: _, x0 = T.B.mbx(r.lms.values, r.lmhi.values); r["lms"] = u.ms1.values; r["mb"], x1 = T.B.mbx(r.lms.values, r.lmhi.values); r["lv"] = r.lv + T.NUM["lean"] * (x1 - r.x.values.astype(float)); r["x"] = x1; o["lms"] = o.lms + shift(o.z.values, o.c.values, "desi")
        o["lmg"] = np.log10(OL.gas(o.lms.values)); o["mb"] = np.log10(10 ** o.lms + 10 ** o.lmg)
        if survey: k = u[cut if light else "s8u"].values.astype(bool); n = np.maximum(1, np.round(4 * u.w.values)).astype(int); r = r[k].loc[r[k].index.repeat(n[k])]
        L = pd.concat([r, o], ignore_index=True); L.to_pickle(os.path.join(STORE, f"list_{name}.pkl")); say(f"   list {name:7s}: {k.sum() if survey else len(r)} radio discs in {len(r)} rows, {len(o)} of DESI")
    S.to_pickle(os.path.join(STORE, "list_same.pkl")); make("all", 1, 1, 1); make("light", 1, 0, 0); make("survey", 0, 1, 0); make("speed", 0, 0, 1); make("cut12", 1, 1, 1, "s12"); T.save("a1_lists")

# ------------------------------------------------------------------ test 2
def part(name, light=""):
    f = os.path.join(T.PLG, "plg1.py"); s = open(f).read(); a = 'os.path.join(E_, "lsp1", "spinners.pkl")'; assert s.count(a) == 1; os.environ["PLG1_LIGHT"] = light; n = {"__name__": "plg1_with_another_list", "__file__": f}; exec(compile(s.replace(a, repr(os.path.join(STORE, f"list_{name}.pkl"))), f, "exec"), n); R = n["partA"](n["STD"]); a1 = [n["spin"](n["STD"], kinds=(k,)) for k in (n["RAD"], ~n["RAD"])]; n["P"](f"  measured a0 by class, radio: " + " ".join(f"{10 ** (x + 10):.2f}" for x in a1[0][1]) + f" (all {10 ** (a1[0][0] + 10):.3f}); DESI: " + " ".join(f"{10 ** (x + 10):.2f}" for x in a1[1][1]) + f" (all {10 ** (a1[1][0] + 10):.3f}); climb radio {n['climb'](a1[0][1]):+.2f}, DESI {n['climb'](a1[1][1]):+.2f}")
    T.OUT[:] = [f"PLG1 part A, list '{name}', " + ("three times the light" if light else "light as frozen")] + n["OUT"]; T.save(f"a1_part_{name}{light}", R)
def load(name, light, other="plg1.py", extra=()):
    f = os.path.join(T.PLG, other); s = open(f).read(); a = 'os.path.join(E_, "lsp1", "spinners.pkl")'
    for q, v in ((a, repr(os.path.join(STORE, f"list_{name}.pkl"))),) + tuple(extra): assert s.count(q) == 1, q; s = s.replace(q, v)
    os.environ["PLG1_LIGHT"] = light; m = types.ModuleType("plg1"); m.__file__ = f; exec(compile(s, f, "exec"), m.__dict__); m.save = lambda *_: None; MOD["plg1"] = m; return m.__dict__      # nothing is written into PLG1's folder
VAR = {"KiDS alone": dict(skies=(0,)), "DECADE alone": dict(skies=(1,)), "rings 65 to 300": dict(rings=(3, 7)), "rings 45 to 205": dict(rings=(2, 6)), "bare halos alone": dict(modes=(False,)), "squeezed alone": dict(modes=(True,)), "radio discs alone": dict(kinds="radio"), "DESI discs alone": dict(kinds="desi"), "stars on DESI's lighter scale": dict(light=True), "each class its own halo": dict(own_halo=True), "concentration 0.1 up": dict(dc=.1), "concentration 0.1 down": dict(dc=-.1)}
def twelve(light="", lo=0, hi=12):
    """PLG1's own twelve rows on the corrected list; not asked for by the page, shown"""
    n = load("all", light)
    for q in list(VAR)[int(lo):int(hi)]: r = n["partA"](dict(n["STD"], **VAR[q]), say=False); say(f"{q:30s} a0 light {r['a_light']:.2e} spin {r['a_spin']:.2e} d {r['d']:+.3f} +- {r['e'][0]:.3f} {r['lines']['L1']:7s} | climb {r['L2']:+.2f} +- {r['e'][1]:.2f} {r['lines']['L2']:7s} | gas {r['L3']:+.3f} {r['lines']['L3']:7s} | SPARC {r['lines']['L4']:7s} -> {r['word']}")
    T.save(f"a1_twelve{light}_{lo}")
def climbs(light="_both", name="all"):
    """the climb of a0 with ordinary mass in PLG1's six classes on the corrected list: measured with its error by chance (discs drawn again with their weights), halos of light, four simulated universes: PLG1's own plg1_after.py climb. Not asked for by the page, shown"""
    n = load(name, light); sys.modules["plg1"] = MOD["plg1"]; q = os.path.join(T.PLG, "plg1_after.py"); keep = sys.argv; sys.argv = ["plg1_after.py", "climb"]; ns = {"__name__": "after", "__file__": q}; exec(compile(open(q).read(), q, "exec"), ns); sys.argv = keep
    S = n["S"]; vb, B, LV, CL, RAD = n["own"](), n["B"], n["LV"].astype(float), n["CL"], n["RAD"]; key = S.k.values; u, first, cnt = np.unique(key, return_index=True, return_counts=True); w = cnt.astype(float); lv, v0, b, cl, rad = LV[first], vb[first], B[first], CL[first], RAD[first]; g = np.random.default_rng(77); f = lambda j, a: middle(lv[j] - n["lawv"](v0[j], a, b[j]), w[j])
    def a0c(J):
        lo, hi = -12., -8.
        for _ in range(26): q = (lo + hi) / 2; lo, hi = (q, hi) if sum(f(j, q) for j in J) > 0 else (lo, q)
        return (lo + hi) / 2
    G_ = [[np.flatnonzero((cl == i) & h) for h in (rad, ~rad)] for i in range(6)]; y = np.array([a0c(J) for J in G_]); e = np.array([[a0c([g.choice(j, len(j)) for j in J]) for J in G_] for _ in range(100)]); c = n["climb"]; Z = [(c(np.array([a0c([J[h]]) for J in G_])), np.std([c(np.array([a0c([g.choice(J[h], len(J[h]))]) for J in G_])) for _ in range(60)], ddof=1)) for h in (0, 1)]
    n["P"](f"  measured again with weights: " + " ".join(f"{10 ** (x + 10):.2f}" for x in y) + f" | {c(y):+.3f} +- {np.std([c(q) for q in e], ddof=1):.3f} by chance; radio {Z[0][0]:+.2f} +- {Z[0][1]:.2f}, DESI {Z[1][0]:+.2f} +- {Z[1][1]:.2f}"); ch = np.std([c(q) for q in e], ddof=1); k0 = CL >= 0; G3 = [CL == i for i in range(6)]; hv = {}
    h = n["weigh"](n["STD"]); hv["halos of light, bare and squeezed halved"] = [n["halo"](h["A"] + h["B"] * (n["LMD"] - 10.4), B, vb, 0., q) for q in (False, True)]
    for t in ("UniverseMachine", "Simba", "TNG100", "TNG300"): U = ns["universe"](t, ns["al"]); z = np.full(len(S), np.nan); z[k0] = n["G"] * 10 ** ns["carry"](U, n["LMD"][k0] + n["UMOFF"], B[k0])[0] / B[k0]; hv[t] = [z]
    n["P"]("climb of a0 less the measured climb, with the error of chance, of star masses (0.1 dex, all discs alike) and of the two kinds of disc (half their difference), added in squares, as the second program's REPORT_2 has it")
    for t, H in hv.items():
        f = lambda x, kd: np.mean([c(np.array([n["read"](.5 * np.log10(n["own"](x) + z), n["own"](x), q, kd) for q in G3])) for z in H]) - c(np.array([n["read"](LV, n["own"](x), q, kd) for q in G3])); d = f(0., (RAD, ~RAD)); es, er = abs(f(.1, (RAD, ~RAD)) - f(-.1, (RAD, ~RAD))) / 2, abs(f(0., (RAD,)) - f(0., (~RAD,))) / 2; w = math.sqrt(ch ** 2 + es ** 2 + er ** 2); n["P"](f"  {t:42s} {d:+.3f} +- {w:.3f} ({ch:.3f}, {es:.3f}, {er:.3f}): {d / w:.1f} errors" + (" (light's own errors not counted here)" if t.startswith("halos") else ""))
    T.OUT[:] = [f"list '{name}', light {light or 'as frozen'}. In the rows of PLG1's program the error by chance counts rows, not discs; the last line has it right"] + n["OUT"]; T.save(f"a1_climbs_{name}{light}")
def more():
    """after the reading, no vote: (1) what each sample asks for on one scale of distance, before and after the recipe, measured and with halos of light: the reader's program with the list exchanged; (2) look-alikes that are alike in colour too"""
    f = os.path.join(T.PLG, "READER", "one_scale.py"); src = open(f).read(); a = 'os.path.join(EXT, "lsp1", "spinners.pkl")'; assert src.count(a) == 1; say("a0 in 1e-10 on a Hubble constant of 67.4: measured; halos of light, three times and as frozen. FASHI's discs moved from 74, all others of the wide samples from 70")
    for name in ("same", "all"):
        L = pd.read_pickle(os.path.join(STORE, f"list_{name}.pkl")); k = ((L.kind == "radio") & (L.tel == "F")).values
        for q in ("lms", "lmhi"): L.loc[k, q] = L.loc[k, q].astype(float) + 2 * math.log10(74 / 70)
        L.to_pickle(os.path.join(STORE, "list_tmp.pkl")); n = {"__name__": "one_scale_with_another_list", "__file__": f}; exec(compile(src.replace(a, repr(os.path.join(STORE, "list_tmp.pkl"))), f, "exec"), n); w = n["Wide"](67.4); keys = ("measured", "three times the light", "as frozen")
        for t, D in (("SPARC, 60", n["SP"]), ("63 others", n["OT"])): c = n["Curves"](D, 67.4); say(f"   {t + (', halos by the list as it was' if name == 'same' else ', halos by the mended list'):44s} " + "; ".join(f"{10 ** (c.a0(q) + 10):.3f}" for q in keys))
        say(f"   wide samples, {'as before' if name == 'same' else 'after the recipe':34s}    " + "; ".join(f"{10 ** (w.a0(q) + 10):.3f}" for q in keys))
        for t, j in (("radio half", w.K[0]), ("DESI half", w.K[1])): say(f"      {t:41s} " + "; ".join(f"{10 ** (T.a0(w.y[q][j], w.gn[j]) + 10):.3f}" for q in keys))
        off = lambda f: np.mean([np.median(w.y["measured"][j] - f(j)) for j in w.K]); say("      the middle disc, log pull, measured less: " + ", ".join(f"law {t} {off(lambda j: T.law(w.gn[j], math.log10(v))):+.3f}" for t, v in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))) + "; " + ", ".join(f"halos of light, {q}, {off(lambda j: w.y[q][j]):+.3f}" for q in keys[1:])); g = np.random.default_rng(9)
        for t, D in (("SPARC", n["SP"]), ("63 others", n["OT"])): m, o = n["alike"](D, "desi", 67.4, g); say(f"      {t} against its look-alikes in star mass and scale length in DESI's half, {m} discs: measured {o['measured'][2]:+.3f} +- {o['measured'][3]:.3f} dex; halos {o['three times the light'][2]:+.3f}")
    for t, rec in (("as found", False), ("after the recipe", True)): V = radio(light=rec); k = in_range(V) & (safe(V) if rec else True); y, gn = pulls(V); q = V["wt"][k] if rec else np.ones(k.sum()); say(f"   FASHI's discs that PLG1 did not use, {t}: {k.sum()} discs, a0 {10 ** (level(y[k], gn[k], q) + 10):.3f}; the middle disc less the law, " + ", ".join(f"{u} {middle(y[k] - T.law(gn[k], math.log10(v)), q):+.3f}" for u, v in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))))
    os.remove(os.path.join(STORE, "list_tmp.pkl")); say("\nlook-alikes among the radio discs that are alike in star mass, hydrogen mass and colour (0.1 mag of g-r, redshift taken out, counts as 0.1 dex)"); Q = curves(); g = np.random.default_rng(10); k0 = lambda z, c: np.mean([kc(a, z, np.clip(c, 0, 1.1)) - kc(b, z, np.clip(c, 0, 1.1)) for a, b in (("g_tab4", "r_tab5"), ("g_tab13", "r_tab14"))], 0)
    for t, new in (("discs that PLG1 did not use", True), ("PLG1's own", False)):
        V = radio(new=new); k = in_range(V) & safe(V); c0 = V["gr"] - k0(V["z"], V["gr"]); C, W_, N, K_ = [], [], [], []
        for q in Q:
            c, w = T.curve_way(q), T.width_way(q)
            if c is None: continue
            d = np.sqrt((V["ms"] - w[3]) ** 2 + (V["hi"] - w[4]) ** 2 + (c0 - (q["gr"] - float(k0(np.array([q["D"] * T.H0 / KM]), np.array([q["gr"]]))[0]))) ** 2); d = np.where(k, d, 9.); j = np.argsort(d)[:60]
            if d[j].max() > .4: continue
            C.append(c[:3]); W_.append(w[:3]); N.append(j); K_.append(q)
        C, W_, N = np.array(C), np.array(W_), np.array(N); f = lambda t: T.a0(2 * t[:, 2] - np.log10(t[:, 0]), t[:, 1] / t[:, 0]); y, gn = pulls(V); m = lambda i: np.array([f(C[i]), f(W_[i]), level(y[N[i].ravel()], gn[N[i].ravel()], V["wt"][N[i].ravel()])]); d = lambda a: np.array([a[..., 0] - a[..., 2], a[..., 0] - a[..., 1], a[..., 1] - a[..., 2]]); v = m(np.arange(len(K_))); e = np.array([m(g.integers(0, len(K_), len(K_))) for _ in range(300)]); D_, E_ = d(v), d(e).std(1, ddof=1); say(f"   {t:30s} {len(K_)} discs with curves: C {10 ** (v[0] + 10):.3f} W {10 ** (v[1] + 10):.3f} N {10 ** (v[2] + 10):.3f} | whole {D_[0]:+.3f} +- {E_[0]:.3f}, reading {D_[1]:+.3f} +- {E_[1]:.3f}, discs {D_[2]:+.3f} +- {E_[2]:.3f}; colour, middle, with curves {np.median([q['gr'] for q in K_]):.2f}")
    T.save("a1_more")
def rest():
    """after the reading, no vote: the third of the fall that is left. Which further drift of star masses with redshift would take it away; are PLG1's own discs and the new ones the same; does a smaller list make worse look-alikes"""
    g = np.random.default_rng(2614); V0 = radio(); say("STW1 A1, the fall that is left after the recipe, new discs. Star masses lowered further by so many dex per unit redshift (infrared light, 3.4 micron, asks for about 1.0 more in the radio half and 0.3 in DESI's than the mean of both tables gives; scratch check, not a clean reference)")
    for x in (0., .5, 1., 1.5):
        V = dict(V0); d = -x * V["z"]; V["own"] = V["own"] + T.G * 1.12 * (10 ** (V["list_ms"] + d) - 10 ** V["list_ms"]) / V["r"] * (74. / T.H0) ** 2; V["ms"], V["list_ms"] = V["ms"] + d, V["list_ms"] + d; k = in_range(V) & safe(V); fall(f"{x:.1f} dex per unit redshift", V, k, V["wt"], g, 60)
    O = radio(new=False); kn, ko = in_range(V0) & safe(V0), in_range(O) & safe(O); X = lambda V, k: np.stack([V["ms"][k], V["hi"][k], np.log10(V["D"][k])], 1); i, j = np.flatnonzero(kn), np.flatnonzero(ko); _, q = cKDTree(X(V0, kn)).query(X(O, ko), k=5); (y1, g1), (y2, g2) = pulls(O), pulls(V0); f = lambda b: (level(y1[j[b]], g1[j[b]], O["wt"][j[b]]), level(y2[i[q[b]].ravel()], g2[i[q[b]].ravel()], V0["wt"][i[q[b]].ravel()])); a = f(np.arange(len(j))); e = np.std([np.subtract(*f(g.integers(0, len(j), len(j)))) for _ in range(100)], ddof=1)
    say(f"\nPLG1's own {len(j)} discs {10 ** (a[0] + 10):.3f}, the new ones alike in star mass, hydrogen mass and distance {10 ** (a[1] + 10):.3f}: {a[0] - a[1]:+.3f} +- {e:.3f} dex"); Q = curves(); R = []
    for _ in range(12): k = np.zeros(len(kn), bool); k[g.choice(i, len(j), False)] = True; R.append(alike(Q, V0, k, V0["wt"], g, draws=3)[2][2])
    say(f"the new discs thinned to the number of PLG1's own, 12 draws: the part 'discs' {np.mean(R):+.3f}, from draw to draw {np.std(R, ddof=1):.3f} (all new ones +0.032, PLG1's own +0.102)"); T.save("a1_rest")
def mass():
    """after the reading, no vote: does the measured a0 climb with ordinary mass in the discs that PLG1 did not use? PLG1's line 2 asks for it; halos of light give +0.28 on its corrected list"""
    g = np.random.default_rng(2615); say("STW1 A1, measured a0 (1e-10) by log ordinary mass (stars and 1.33 times hydrogen), on one scale of distance; slope of each disc's log a0 per factor ten in ordinary mass, nothing else in the fit (100 redraws)"); E = [9.7, 10., 10.2, 10.4, 10.6, 10.8, 11.05, 11.4]; say(f"{'':52s}" + " ".join(f"{a:g}-{b:g}".rjust(9) for a, b in zip(E[:-1], E[1:])))
    for t, new, tel, rec in (("FASHI, not used, as found", True, "F", 0), ("FASHI, not used, after the recipe", True, "F", 1), ("   the same, 150 Mpc and nearer", True, "F", 2), ("   the same, cut at 12", True, "F", 3), ("other catalogues, not used, after the recipe", True, "AC", 1), ("PLG1's own FASHI discs, as found", False, "F", 0), ("PLG1's own FASHI discs, after the recipe", False, "F", 1)):
        V = radio(new=new, tel=tel, light=rec > 0); k = in_range(V) & (np.ones(len(V["ms"]), bool) if rec == 0 else safe(V, 12. if rec == 3 else 8.)); k &= (V["D"] < 150) if rec == 2 else True; w = V["wt"] if rec else np.ones(len(k)); m = np.log10(10 ** V["ms"] + 1.33 * 10 ** V["hi"]); y, gn = pulls(V); o = []
        for a, b in zip(E[:-1], E[1:]): j = np.flatnonzero(k & (m >= a) & (m < b)); o.append(f"{10 ** (level(y[j], gn[j], w[j]) + 10):.2f}/{len(j)}" if len(j) >= 25 else "-")
        la, ea, p, e = slopes(V, k & (m >= 9.7) & (m < 11.4), w, [m], g, 100); say(f"   {t:46s} : " + " ".join(q.rjust(9) for q in o) + f" | {p[0]:+.3f} +- {e[0]:.3f}")
    T.save("a1_mass")
def line2():
    """after the reading, no vote: PLG1's line 2 (does a0 climb with mass?) and its level put to the discs that PLG1 did not use. Halos of light from the corrected list's own fit, tied to star mass through DESI's scale as fitted on PLG1's own radio discs; bare and squeezed halved; six classes and catalogue distances as there"""
    n = load("all", "_both"); g = np.random.default_rng(2616); R = {q: json.load(open(os.path.join(HERE, f"stw1_a1_part_{l}.json"))) for q, l in (("three times the light", "all_both"), ("as frozen", "all"))}; L = pd.read_pickle(os.path.join(STORE, "list_all.pkl")); L = L[L.kind == "radio"].drop_duplicates("k"); m = np.polyfit(L.lms.values.astype(float) - 10.4, L.lmd.values.astype(float), 1); EF = n["EF"]; say(f"STW1 A1, PLG1's line 2 put to FASHI's discs that PLG1 did not use. DESI's star mass = {m[1]:.3f} + {m[0]:.3f} (own - 10.4), from {len(L)} radio discs that have both")
    sys_ = R["three times the light"]["e"]
    for t, tel, D1, cut in (("all", "F", 1e9, 8.), ("150 Mpc and nearer", "F", 150., 8.), ("cut at 12", "F", 1e9, 12.), ("other catalogues", "AC", 1e9, 8.)):
        V = radio(H=T.H0, other=T.H0, tel=tel); k = in_range(V) & safe(V, cut) & (V["D"] < D1); md = np.polyval(m, V["ms"] - 10.4); cl = np.where((md >= EF[0]) & (md < EF[-1]), np.digitize(md, EF) - 1, -1); mb = np.log10(10 ** V["ms"] + 1.33 * 10 ** V["hi"]); y, gn = pulls(V); w = V["wt"]; vb = V["own"]; F = {"measured": [y]}
        for q, r in R.items(): lm = r["halo"]["A"] + r["halo"]["B"] * (md - 10.4); F[q] = [np.log10((vb + n["halo"](lm, V["r"], vb, 0., s)) / V["r"]) for s in (False, True)]
        J = [np.flatnonzero(k & (cl == i)) for i in range(6)]; x = np.array([np.median(mb[j]) for j in J]); c = lambda a: np.polyfit(x - x.mean(), a, 1)[0]; a = {q: np.mean([[level(u[j], gn[j], w[j]) for j in J] for u in f], 0) for q, f in F.items()}; al = {q: np.mean([level(u[k], gn[k], w[k]) for u in f]) for q, f in F.items()}; bt = np.std([c(np.array([level(y[b], gn[b], w[b]) for b in (g.choice(j, len(j)) for j in J)])) for _ in range(60)], ddof=1); say(f"\n{t}: {k.sum()} discs, by class {[len(j) for j in J]}; log ordinary mass " + " ".join(f"{v:.2f}" for v in x))
        for q in a: say(f"   {q:24s} a0 {10 ** (al[q] + 10):.3f}; by class " + " ".join(f"{10 ** (v + 10):.2f}" for v in a[q]) + f"; climb {c(a[q]):+.3f}" + (f" +- {bt:.3f} by chance" if q == "measured" else f"; less measured {c(a[q]) - c(a['measured']):+.3f} +- {R[q]['e'][1]:.3f} ({abs(c(a[q]) - c(a['measured'])) / R[q]['e'][1]:.1f}), level {al[q] - al['measured']:+.3f} +- {R[q]['e'][0]:.3f} (errors of PLG1's part A on the corrected list)"))
    T.save("a1_line2")
def line3():
    """after the reading, no vote: PLG1's line 3 (gas-rich discs turn slower) put to the discs that PLG1 did not use, in its own way: slope of log speed less the law's with log gas share at equal ordinary mass, own level for each quarter step. And the slopes of log a0 with star mass, hydrogen mass and distance, measured and with halos of light. The law: 0"""
    n = load("all", "_both"); g = np.random.default_rng(2617); R = {q: json.load(open(os.path.join(HERE, f"stw1_a1_part_{l}.json"))) for q, l in (("three times the light", "all_both"), ("as frozen", "all"))}; L = pd.read_pickle(os.path.join(STORE, "list_all.pkl")); L = L[L.kind == "radio"].drop_duplicates("k"); m = np.polyfit(L.lms.values.astype(float) - 10.4, L.lmd.values.astype(float), 1)
    def slope(y, x, mb, w):
        s = np.floor(mb / .25).astype(int); X = np.stack([x, mb - (s + .5) * .25] + [(s == j).astype(float) for j in np.unique(s)], 1); u = np.ones(len(y))
        for _ in range(25): t = u * w; c = np.linalg.solve((X.T * t) @ X, (X.T * t) @ y); r = y - X @ c; h = 1.345 * 1.4826 * middle(abs(r), w) + 1e-9; u = np.minimum(1, h / np.maximum(abs(r), 1e-12))
        return c[0]
    V0 = radio(new=False); f = catalogue(); i0 = pd.read_pickle(os.path.join(EXT, "lsp1", "radio_all.pkl")).drop_duplicates("k").set_index("k").reindex(V0["k"]); q = f.reindex(pd.to_numeric(i0.id).values); S0, rb = q.S_bf.values / 1000, q.rms_beam.values; say("KNOWN ANSWER: made-up surveys as in check (a), every disc by the law with one a0, so no trend with gas; then the same with a trend of -0.050 planted. Slope of speed with gas share, as found and after the recipe (errors from four surveys)")
    for sc, tr in ((.05, 0.), (.08, 0.), (.05, -.05), (.08, -.05)):
        o = []
        for t in range(4):
            r_ = np.random.default_rng(300 + t); j = r_.integers(0, len(S0), 40000); up = 10 ** r_.uniform(-.5, .1, len(j)); M = {v: V0[v][j] for v in ("ms", "hi", "r", "own", "tilt")}; mb, x = T.B.mbx(M["ms"], M["hi"]); M["lv"] = .5 * (T.law(M["own"] / M["r"], math.log10(.8e-10)) + np.log10(M["r"])) + r_.normal(0, sc, len(j)) - np.where(r_.random(len(j)) < .1, abs(r_.normal(0, .15, len(j))), 0) + tr * x; M["W"] = 2 * 10 ** M["lv"] * np.sin(np.radians(M["tilt"])); C = found(S0[j] * up, M["W"], rb[j]); M["snr"] = V0["snr"][j] * up * np.sqrt(V0["W"][j] / M["W"]); k = (r_.random(len(j)) < C) & (M["snr"] >= 8); M = {v: u[k] for v, u in M.items()}; mb, x, w = mb[k], x[k], 1 / np.maximum(C[k], .05); y, gn = pulls(M); z = lambda w, a: (y - T.law(gn, level(y[a], gn[a], w[a]))) / 2; al, sf = np.ones(len(y), bool), safe(M); o.append((slope(z(np.ones(len(y)), al), x, mb, np.ones(len(y))), slope(z(w, sf)[sf], x[sf], mb[sf], w[sf])))
        v, e = np.mean(o, 0), np.std(o, 0, ddof=1) / 2; say(f"   {'PASS' if abs(v[1] - tr) < .01 else 'FAIL'} scatter {sc}, planted {tr:+.3f}: as found {v[0]:+.3f} +- {e[0]:.3f}, after the recipe {v[1]:+.3f} +- {e[1]:.3f}")
    say("\nSTW1 A1, PLG1's line 3 put to FASHI's discs that PLG1 did not use (PLG1's corrected list: halos of light -0.083, measured -0.062 +- 0.019 from GSH1)")
    for t, new, light, cut, wtd in (("new discs, as found", True, False, None, 0), ("new discs, after the recipe", True, True, 8., 1), ("   cut at 12", True, True, 12., 1), ("   cut at 20", True, True, 20., 1), ("PLG1's own discs, as found", False, False, None, 0), ("PLG1's own discs, after the recipe", False, True, 8., 1)):
        V = radio(new=new, light=light, H=T.H0, other=T.H0); k = np.flatnonzero(in_range(V) & (safe(V, cut) if cut else np.ones(len(V["ms"]), bool))); w = V["wt"][k] if wtd else np.ones(len(k)); mb, x = T.B.mbx(V["ms"], V["hi"]); mb, x = mb[k], x[k]; y, gn = pulls(V); y, gn, r, vb = y[k], gn[k], V["r"][k], V["own"][k]; md = np.polyval(m, V["ms"][k] - 10.4); o = []
        F = {"measured": [y]}; F.update({q: [np.log10((vb + n["halo"](v["halo"]["A"] + v["halo"]["B"] * (md - 10.4), r, vb, 0., s)) / r) for s in (False, True)] for q, v in R.items()}); z = lambda u: (u - T.law(gn, level(u, gn, w))) / 2; f = z(y); e = np.std([slope(f[i], x[i], mb[i], w[i]) for i in (g.integers(0, len(k), len(k)) for _ in range(60))], ddof=1); say(f"\n{t}: {len(k)} discs. speed against gas share: measured {slope(f, x, mb, w):+.3f} +- {e:.3f}; " + "; ".join(f"halos of light, {q} {np.mean([slope(z(u), x, mb, w) for u in F[q]]):+.3f}" for q in R))
        al = np.ones(len(k), bool); xs = [V["ms"][k], V["hi"][k], np.log10(V["D"][k] / 100)]
        for q, f_ in F.items():
            c = [slopes(dict(lv=(u + np.log10(r)) / 2, r=r, own=vb), al, w, xs, g, 40 if q == "measured" else 2) for u in f_]; p = np.mean([v[2] for v in c], 0); say(f"      log a0, {q:22s}: star mass {p[0]:+.2f}, hydrogen {p[1]:+.2f}, distance {p[2]:+.2f}" + (" +- " + ", ".join(f"{v:.2f}" for v in c[0][3]) if q == "measured" else ""))
    T.save("a1_line3")
def partb(name="all", light="_both"):
    """PLG1's part B, the four simulated universes, on another list: its own program as it stands, outputs kept here"""
    f = os.path.join(T.PLG, "plg1.py"); s = open(f).read(); o = os.path.join(HERE, f"stw1_a1_partb_{name}{light}")
    for q, v in (('os.path.join(E_, "lsp1", "spinners.pkl")', repr(os.path.join(STORE, f"list_{name}.pkl"))), ('os.path.join(H, n + ".json")', repr(o + ".json")), ('os.path.join(H, n + ".out")', repr(o + ".out"))): assert s.count(q) == 1, q; s = s.replace(q, v)
    os.environ["PLG1_LIGHT"] = light; keep = sys.argv; sys.argv = ["plg1.py", "sims"]; exec(compile(s, f, "exec"), {"__name__": "__main__", "__file__": f}); sys.argv = keep
def infrared():
    """is the light correction real? PLG1's own discs: our star masses less those from infrared light (3.4 micron, half a sun per sun of light as for SPARC, its own shift of bands put right with 2.8 mag per unit redshift), and our colours less DESI's corrected ones, both against redshift. The infrared light of a whole galaxy is the atlas's r light times the ratio of infrared to r in its main piece"""
    from astropy.io import fits
    S = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); a = T.B.atlas(); D = fits.open(os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; w = S.row.values.astype(int); k = S.k.values.astype(int); GR, z = np.array(D["G_R"])[w].astype(float), np.array(D["Z"])[w].astype(float); c = a.gr.values[k].astype(float); fr, f1, rm = (a[q].values.astype(float) for q in ("flux_r", "flux_w1", "r_mag_sb26")); rad = (S.kind == "radio").values
    with np.errstate(all="ignore"): m1 = 22.5 - 2.5 * np.log10(np.maximum((f1 * 10 ** (.4 * (22.5 - rm)) / fr)[k], 1e-3))
    d = S.D.values.astype(float) * np.where(rad, 1., 1 + z); mw = math.log10(.5) + .4 * (5.92 - (m1 - 5 * np.log10(d * 1e5) + 2.8 * z)); ok = np.isfinite(mw) & np.isfinite(c) & np.isfinite(GR) & (fr[k] > 0) & (f1[k] > 0) & (z > .01) & (abs(c - GR) < .3); g = np.random.default_rng(3)
    def drift(y, xs, k, n=200):
        X = np.stack([np.ones(k.sum())] + [x[k] for x in xs], 1); y = y[k]
        def one(i):
            u = np.ones(len(i))
            for _ in range(20): p = np.linalg.lstsq(X[i] * np.sqrt(u)[:, None], y[i] * np.sqrt(u), rcond=None)[0]; u = 1 / np.maximum(abs(y[i] - X[i] @ p), .01)
            return p[1]
        return one(np.arange(len(y))), np.std([one(g.integers(0, len(y), len(y))) for _ in range(n)], ddof=1)
    both = (("g_tab4", "r_tab5"), ("g_tab13", "r_tab14")); say(f"STW1 A1, no vote: are the published light corrections real? {ok.sum()} of PLG1's {len(S)} discs with infrared light")
    p, e = drift(c - GR, [z, GR - .5, (GR - .5) * z], ok); say(f"our colour less DESI's corrected colour, drift per unit redshift at one corrected colour: {p:+.2f} +- {e:.2f} mag; the published tables say " + ", ".join(f"{drift(kc(a_, z, np.clip(c, 0, 1.1)) - kc(b_, z, np.clip(c, 0, 1.1)), [z, GR - .5, (GR - .5) * z], ok, 2)[0]:+.2f} ({a_} and {b_})" for a_, b_ in both))
    for t, q, kind in (("radio half", rad, "radio"), ("DESI half", ~rad, "desi")):
        y = S.lms.values.astype(float) - mw; xs = [z, mw - 10, (mw - 10) ** 2, GR - .5]; o = []
        for n, s_ in (("as listed", None), ("mean of both sets", both), ("tables 4 and 5", both[:1]), ("tables 13 and 14", both[1:])): p, e = drift(y + (shift(z, c, kind, s_) if s_ else 0.), xs, ok & q); o.append(f"{n} {p:+.2f} +- {e:.2f}")
        say(f"{t}: our star mass less the infrared one, dex per unit redshift at one infrared mass and corrected colour: " + "; ".join(o))
    T.save("a1_infrared")
if __name__ == "__main__": dict(infrared=infrared, partb=partb, check=check, fresh=fresh, rows=rows, lists=lists, part=part, twelve=twelve, climbs=climbs, more=more, rest=rest, mass=mass, line2=line2, line3=line3)[sys.argv[1]](*sys.argv[2:])

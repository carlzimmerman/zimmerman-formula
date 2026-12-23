#!/usr/bin/env python3
"""ENV3 step 5, section 7: four theories on gate G11a's 48 numbers (line 73.68). Model = own term of the lens by theory (satellites cut at the tidal radius of that theory) + the made surroundings of the list, hosts of satellites in them, the same for every theory.
nice -n 10 python3 -B env3_grade.py control -> control 4 only.   nice -n 10 python3 -B env3_grade.py -> env3_grade.out, .json (after env3_check.py). The gate's harness is read through NWT31R's library and form B through NWT14's, nothing there is changed.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, contextlib
from env3_stack import *
_a = sys.argv; sys.argv = sys.argv[:1]; sys.path[:0] = [os.path.join(NW, "NWT31R_blind_review"), os.path.join(NW, "NWT14_inverse_profile")]
with contextlib.redirect_stdout(io.StringIO()): import step3lib as L, nwt14_response as N14
sys.argv = _a; K = L.K; Z = K.Z; FEET = L.FEET; LINE = 73.68; IX = K.IX; RG = K.RG; L15 = Z["L15"]; ONLY = sys.argv[1:] == ["control"]; P = Out("env3_grade" + ("_control" if ONLY else "")); P(__doc__.split("\n")[0]); assert np.allclose(Z["RR"], RC, rtol=2e-2)
def formB(f):
    memo = {}
    def F(Mb, r):
        k = (round(np.log10(Mb), 5), len(r))
        if k not in memo: memo[k] = N14.M3_BASE(f, Mb, .3, 3, "R6cX")(np.asarray(r) / 1e3)
        return memo[k]
    return F
FB = {f: formB(f) for f in FEET}; FL = {f: (lambda Mb, r, f=f: L.law(Mb, r, f)) for f in FEET}
for q, f in enumerate(FEET):
    for nm, F, ref in (("form B", FB[f], (199.1118, 195.8267)[q]), ("law alone", FL[f], (127.03, 95.08)[q])): x = K.chi2(sum(K.parts(q, F))); P.check(f"control 4 {nm} {f}", abs(x - ref) < .1, f"{x:.2f}, record {ref}")
if ONLY: P.save(); sys.exit(1 if P.bad else 0)
J = json.load(open(os.path.join(HERE, "env3_check.json"))); J6 = json.load(open(os.path.join(HERE, "env3_rule.json"))); A = J["use_A"]; words = J["word"] != "NOT GOOD ENOUGH"; P(f"section 5: {J['word']}; section 6: {J6['word']}; factor on the surroundings {A:.3f}" + ("" if words else "; the grades below are INFORMATION WITHOUT WORDS")); Q = measured(); RES = {}
# ---- made lenses of the list, all three directions together
S = {k: np.concatenate([E3sky(a)[k] for a in range(3)]) for k in ("b", "lm", "ms", "mh", "sat", "host", "hd", "zs", "iso")}; WT = np.concatenate([weights(E3sky(a), Q, 1)[:, 6] for a in range(3)]); k = WT > 0; S = {q: v[k] for q, v in S.items()}; WT = WT[k]; zbar = float(np.average(S["zs"], weights=WT))
p = E2.load("pool"); V = p["V"] & (cb(np.nan_to_num(p["lm"])) >= 0); lmV, urV, zV = p["lm"][V], np.nan_to_num(p["ur"][V], nan=0), p["zp"][V]; early = urV > 2; eb = np.arange(8.5, 11.01, .1); fe = np.array([early[(lmV >= x) & (lmV < x + .1)].mean() if ((lmV >= x) & (lmV < x + .1)).sum() > 30 else 0. for x in eb[:-1]]); fg = lambda m: np.log10(1 + 10 ** (-.69 * m + 6.63)); rng = np.random.default_rng(77); eS = rng.random(len(WT)) < fe[np.clip(((S["lm"] - 8.5) / .1).astype(int), 0, len(fe) - 1)]
LGL = np.arange(8.4, 12.21, .05); MASS = {"gate": S["lm"] + fg(S["lm"]) + .095 + .15 * eS, "NWT32R": S["lm"] + fg(S["lm"]) + .15 * eS}; wV = Q["wz"][np.clip(((zV - .1) / .02).astype(int), 0, 19), 6]; mV = lmV + fg(lmV) + .15 * early; HV = np.array([np.histogram(np.clip(mV[cb(lmV) == b], LGL[0], LGL[-1] - .001), np.r_[LGL - .025, LGL[-1] + .025], weights=wV[cb(lmV) == b])[0] for b in range(4)]); HV /= HV.sum(1)[:, None]
mb = lambda lg, w: np.log10(np.average(10 ** lg, weights=w)); P("mean log mass of ordinary matter per bin: the gate's harness " + ", ".join(f"{np.log10(Z['WL'][:, b] @ 10 ** Z['lgl']):.3f}" for b in range(4)) + "; made lenses with the gate's recipe " + ", ".join(f"{mb(MASS['gate'][S['b'] == b], WT[S['b'] == b]):.3f}" for b in range(4)) + "; NWT32R's masses (the real list) " + ", ".join(f"{np.log10(HV[b] @ 10 ** LGL):.3f}" for b in range(4)) + "; stars in the made sky " + ", ".join(f"{mb(S['ms'][S['b'] == b], WT[S['b'] == b]):.3f}" for b in range(4)))
# ---- own terms
step = lambda m: np.diff(m, prepend=0.); RGM = RG / 1e3; MHG = np.arange(10., 15.01, .1); lnk = lambda m: np.clip(np.round((np.log10(m) - MHG[0]) / .1).astype(int), 0, len(MHG) - 1); HP = {cf: np.array([m3(np.maximum(RGM * (1 + zbar), 1e-5), halo(10 ** x, cf)) / 10 ** x for x in MHG]) for cf in (1., .8, 1.2)}
sat = np.flatnonzero(S["sat"] & (S["host"] >= 0)); Hm = load("um")["H"][:, 3].astype(float) / h; Mho = Hm[S["host"][sat]]; dph = np.maximum(S["hd"][sat], 1e-3) / (1 + zbar)
def tidal(M3s, cf):
    """index into RG of the tidal radius: rt^3 2 M_host(d) = d^3 m(rt), the largest such rt below the host's distance; M3s: enclosed mass of each satellite on RG (n, 3000)"""
    MH = Mho * HP[cf][lnk(Mho), np.clip(np.searchsorted(RGM, dph), 0, len(RGM) - 1)]; g = M3s * dph[:, None] ** 3 - 2 * MH[:, None] * RGM[None] ** 3; ok = (g >= 0) & (RGM[None] <= dph[:, None]); return np.where(ok.any(1), len(RGM) - 1 - np.argmax(ok[:, ::-1], 1), 0)
def own(kind, F, mass, cf, cut):
    """mean own term per bin (4, 15) over the made lenses, and the ratio cut over uncut that the satellites bring. kind 1: depends on ordinary mass alone; kind 2: larger of law and halo"""
    lg = np.clip(np.round((MASS[mass] - LGL[0]) / .05).astype(int), 0, len(LGL) - 1); FT = np.array([F(10 ** x, RG) for x in LGL]); im = lnk(np.maximum(S["mh"] - 10 ** S["ms"], 1e10)); o = np.zeros((4, NR)); u = np.zeros((4, NR)); den = np.bincount(S["b"], WT, 4)
    g = lambda a, m: FT[a] if kind == 1 else np.maximum(FT[a], 10 ** LGL[a] + 10 ** MHG[m] * HP[cf][m]); code = lg * (1 if kind == 1 else 100) + (0 if kind == 1 else im); isat = np.zeros(len(WT), bool); isat[sat] = True; jt = np.full(len(WT), len(RGM) - 1)
    if cut:
        for i0 in range(0, len(sat), 3000): s = sat[i0:i0 + 3000]; mm = FT[lg[s]] if kind == 1 else np.maximum(FT[lg[s]], 10 ** LGL[lg[s]][:, None] + 10 ** MHG[im[s]][:, None] * HP[cf][im[s]]); sl = slice(i0, i0 + 3000); jt[s] = tidal_(mm, sl, cf)
    for q in np.unique(code):
        s = np.flatnonzero(code == q); a, m = (q, 0) if kind == 1 else (q // 100, q % 100); C = L15 * step(g(a, m)); T = C.sum(1); o += np.bincount(S["b"][s], WT[s], 4)[:, None] * T; u += np.bincount(S["b"][s], WT[s], 4)[:, None] * T
        if cut:
            s = s[isat[s]]
            if len(s): CC = np.cumsum(C, 1); D = CC[:, jt[s]].T - T
            for b in range(4):
                e = S["b"][s] == b
                if e.any(): o[b] += WT[s[e]] @ D[e]
    return o / den[:, None], u / den[:, None], np.median(RGM[jt[sat]] / dph) if cut else np.nan
def tidal_(mm, sl, cf):
    global Mho, dph
    a, b = Mho, dph; Mho, dph = a[sl], b[sl]
    try: return tidal(mm, cf)
    finally: Mho, dph = a, b
def harness(q, F, mass):
    if mass == "gate": return K.parts(q, F)[0].reshape(4, NR)
    T = np.array([L15 @ step(F(10 ** x, RG)) for x in LGL]); return HV @ T
MD = {cf: made(Q, cf=cf) for cf in (1., .8, 1.2)}; ML = made(Q, light=1.); MU = made(Q, uncut=True); PT = lambda Mb, r: Mb * np.ones(len(r)); TH = ("ordinary halos", "law alone", "larger of law and halo", "form B"); memo = {}
def ownterm(t, f, mass="gate", cf=1., cut=True):
    key = (t, f if t != "ordinary halos" else "", mass, cf, cut)
    if key not in memo:
        q = FEET.index(f)
        if t == "ordinary halos": M = MD[cf] if cut else MU; memo[key] = (M["list", "own"][0] + harness(q, PT, mass), np.nan)
        else: F = FB[f] if t == "form B" else FL[f]; o, u, r = own(2 if t.startswith("larger") else 1, F, mass, cf, cut); u1 = u if not t.startswith("larger") else own(1, F, mass, cf, False)[0]; memo[key] = (harness(q, F, mass) * (o / u1), r)          # the harness's level, times (made lenses with halo and cut) over (made lenses, this field alone, uncut)
    return memo[key]
def carry(t, f):
    """what the law (or form B) adds to the counted neighbours beyond their matter and halos, NWT31R's way"""
    bc = L.fun("bc", f, "soft", "none", 1., 1., sel="kids"); F = FB[f] if t == "form B" else FL[f]; mx = lambda Mb, r: np.maximum(F(Mb, r), bc(Mb, r)); return (L.nbf(mx) - L.nbf(bc)).reshape(4, NR)
def covq(M, A, own_): q = A * M["list", "sur"][1] + (M["list", "own"][1] if own_ else 0); q = q.reshape(3, 4, 60); d = q - q.mean(1, keepdims=True); return np.einsum("aqi,aqj->ij", d, d) / 3 / 4 / 3
def grade(m, C, ix=IX): ix = np.asarray(ix); r = (K.d - m.reshape(60))[ix]; return float(r @ np.linalg.solve((Z["COV"] + C)[np.ix_(ix, ix)], r))
PR = dict(middle=[i for i in IX if RC[i % 15] > .4 and RC[i % 15] < 1.1], outer=[i for i in IX if RC[i % 15] > 1.1], inner=[i for i in IX if RC[i % 15] < .4]); s48 = np.sqrt(np.diag(Z["COV"])).reshape(4, NR); dd = K.d.reshape(4, NR)
P(f"list in the made sky: {len(WT):,} lenses, mean redshift {zbar:.3f}. Data 48 numbers, published errors plus the spread of the made sky; line {LINE}\n")
P("made surroundings of the list (times the factor), Msun/pc^2:"); [P(f"   bin {b + 1} " + " ".join(f"{x:6.2f}" for x in A * MD[1.]["list", "sur"][0][b])) for b in range(4)]
for f in FEET:
    P(f"\n===== {f}")
    for t in TH:
        oh = t == "ordinary halos"; X = {}; add = lambda o, M: o + A * M["list", "sur"][0]; C = covq(MD[1.], A, oh); o0, r0 = ownterm(t, f); m0 = add(o0, MD[1.]); X["main"] = grade(m0, C); X["satellites not cut"] = grade(add(ownterm(t, f, cut=False)[0], MD[1.]), C); X["NWT32R's masses"] = grade(add(ownterm(t, f, mass="NWT32R")[0], MD[1.]), C)
        if not oh: X["neighbours carry it too"] = grade(m0 + carry(t, f), C)
        X["matter outside left out"] = grade(add(o0, ML), covq(ML, A, oh)); X["concentration 0.8"] = grade(add(ownterm(t, f, cf=.8)[0], MD[.8]), covq(MD[.8], A, oh)); X["concentration 1.2"] = grade(add(ownterm(t, f, cf=1.2)[0], MD[1.2]), covq(MD[1.2], A, oh))
        rows = [v for k_, v in X.items() if k_ != "main"]; under = sum(v <= LINE for v in rows); w = "MEETS THE LINE" if X["main"] <= LINE and under >= len(rows) / 2 else "MISSES THE LINE" if X["main"] > LINE and under <= 1 else "TURNS ON THE CHOICES"; P(f"{t}: chi2 {X['main']:.1f}" + (f"  {w}" if words else "  (no word)") + f"   rows: " + ", ".join(f"{k_} {v:.1f}" for k_, v in X.items() if k_ != "main") + f"; under the line {under} of {len(rows)}" + ("" if oh else f"; tidal radius over distance, median {r0:.2f}"))
        bb = [grade(m0, C, [i for i in IX if i // 15 == b]) for b in range(4)]; rr = {k_: grade(m0, C, v) for k_, v in PR.items()}; P("      by bin (12 numbers each) " + ", ".join(f"{x:.1f}" for x in bb) + "; by range " + ", ".join(f"{k_} {rr[k_]:.1f} of {len(PR[k_])}" for k_ in KN)); wt = 1 / s48 ** 2; res = {}
        for k_ in KN: ii = sorted({i % 15 for i in PR[k_]}); res[k_] = [(wt[b, ii] @ (dd - m0)[b, ii]) / wt[b, ii].sum() for b in range(4)], [wt[b, ii].sum() ** -.5 for b in range(4)]
        P("      data less model, Msun/pc^2, bins 1 to 4: " + "; ".join(f"{k_} " + " ".join(f"{x:+.2f}({abs(x) / e:.1f})" for x, e in zip(*res[k_])) for k_ in KN) + "   (in brackets: errors)"); RES[f"{t}|{f}"] = dict(rows=X, bins=bb, ranges=rr, word=w if words else None, model=m0, own=o0)
        if A == 1 and not words: a_ = J["A"]; m1 = o0 + a_ * MD[1.]["list", "sur"][0]; P(f"      information: with the factor {a_:.3f} that ALL galaxies ask for: {grade(m1, covq(MD[1.], a_, oh)):.1f}"); RES[f"{t}|{f}"]["with_A"] = grade(m1, covq(MD[1.], a_, oh))
    P("      no own term, surroundings alone: " + f"{grade(A * MD[1.]['list', 'sur'][0], covq(MD[1.], A, False)):.1f}")
P.save(RES); sys.exit(1 if P.bad else 0)

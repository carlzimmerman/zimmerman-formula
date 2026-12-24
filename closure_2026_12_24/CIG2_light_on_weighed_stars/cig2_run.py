"""CIG2, first program: the light of lone galaxies against the law fed with stars weighed by their motions. python3 -W ignore -B cig2_run.py checks | planted | final
checks: section 8, on planted light and cross shear -> cig2_checks.out; planted: the whole reading on planted light -> cig2_PLANTED.out; final: the reading -> cig2_final.out, .json
Light, redraws, gas and the law's light are CIG1's (cig1_lib). Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, sys, math, json, time; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(ME)), "closure_2026_12_23", "CIG1_light_a0_by_colour"))
from cig1_lib import *; from scipy.spatial import cKDTree
T0 = time.time(); OUT = []; L10 = math.log(10); FEET = {"canonical": .93603, "alt": 1.1312}; GN = 4.30091e-6; A1K = 1e-10 * 3.0857e16 / 1e6 * 1e3  # kpc (km/s)^2 / Msun; 1e-10 m/s^2 in (km/s)^2/kpc
GI, NB, LIM = .25, 500, .08
def P(s=""): print(s, flush=True); OUT.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); return ok

# ---------------------------------------------------------------- the weighed galaxies
C = catalogue(); NEW = match(REAL)["lm"]; WIS = np.full(len(C["lm"]), np.nan); _t = np.load(os.path.join(EXT, "wfi14", "masses.npz")); WIS[_t["row"]] = _t["B"]
def manga():
    F = fits.open(os.path.join(EXT, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); j = F[1].data; f = lambda t, k: np.array(t[k], float); u = np.zeros(len(j), bool); u[np.unique(np.array(j["mangaid"]).astype(str), return_index=True)[1]] = True
    U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]; e, i = cKDTree(U(C["ra"], C["de"])).query(U(f(j, "obj_ra"), f(j, "obj_dec"))); z = f(j, "z")
    g = u & (np.array(j["Qual"]) >= 1) & (e * 206265 < 1.5) & (np.abs(C["z"][i] - z) < .002) & (C["fl"][i] == 0) & (C["lm"][i] > 10.4) & (C["lm"][i] < 11.8) & np.isfinite(NEW[i]); k = np.flatnonzero(g); i = i[k]; sat = np.array(fits.getdata(os.environ["WFI7_CAT"], 1)["P_SAT"], float)
    o = dict(old=C["lm"][i].astype(float), new=NEW[i], wis=WIS[i], red=C["q"][i] == 1, z=z[k], psat=sat[i])
    q = dl(z[k], 70., .3) / (1 + z[k]) ** 2 / f(j, "DA")[k]; o["dist"] = q                     # the table is on H0 67.77 (amendment A2, 1)
    for h in (2, 4, 5): t = F[h].data; o[f"M{h}"] = 10 ** f(t, "log_Mt_rhalf")[k] * q; o[f"r{h}"] = f(t, "rhalf_arcsec")[k] / 206265 * f(j, "DA")[k] * 1e3 * q
    return o
def gas(new, red): return np.where(red, 10 ** hot(new), 10 ** cold(new))                          # over the star mass as catalogued (new)
def weigh(D, a0, h=4, gi=GI):
    """log M_w: twice the ordinary matter inside the half-light sphere by the law, less the gas there"""
    M, r = D[f"M{h}"], D[f"r{h}"]; g = GN * M / r ** 2; b = M * g / (g + a0 * A1K); return np.log10(np.maximum(2 * (b - np.where(D["red"], 0., gi * gas(D["new"], D["red"]) * 10 ** D["new"])), 1.))
def cols(tie, old, new, wis): return np.column_stack([np.ones(len(old))] + [x - 11 for x in dict(both=(old, new), old=(old,), new=(new,), wis=(wis,))[tie]])
def line(D, y, red, tie="both", keep=None, nb=0, seed=7):
    """straight-line fit per colour, clipped once at 4 robust errors; rows: as it is, nb bootstrap draws"""
    k = np.flatnonzero((D["red"] == red) & np.isfinite(y) & (True if keep is None else keep) & (np.isfinite(D["wis"]) if tie == "wis" else True)); X, Y = cols(tie, D["old"], D["new"], D["wis"])[k], y[k]; rg = np.random.default_rng(seed + red); o = []
    for b in range(nb + 1): i = np.arange(len(k)) if b == 0 else rg.integers(0, len(k), len(k)); B = np.linalg.lstsq(X[i], Y[i], rcond=None)[0]; e = Y[i] - X[i] @ B; m = np.median(e); c = np.abs(e - m) <= max(4 * 1.48 * np.median(np.abs(e - m)), 1e-6); o.append(np.linalg.lstsq(X[i][c], Y[i][c], rcond=None)[0])
    return np.array(o), len(k)

# ---------------------------------------------------------------- lenses and light
class Lens:
    """lenses of one colour in both skies with a new mass"""
    def __init__(s, col):
        s.col, s.red = col, col == "red"; s.k, s.n, s.w, s.v, s.old, s.new, s.wis = {}, {}, {}, {}, {}, {}, {}
        for q, nm in enumerate(SKIES):
            S = sky(nm); a = NEW[S.k]; k = np.flatnonzero((S.red == s.red) & np.isfinite(a)); s.k[nm] = k; s.n[nm] = G.redraws(S, k, 1000 * q + COLS.index(col)); s.w[nm] = S.O[k, 2, :NR]; s.v[nm] = S.var(k)[:NR]; s.old[nm], s.new[nm], s.wis[nm] = S.lm[k].astype(float), a[k], WIS[S.k[k]]; s.den = getattr(s, "den", {}); s.den[nm] = s.n[nm] @ s.w[nm]
        s.Y = {}
    def light(s, L):
        if s.Y.get("of") is not L: s.Y = dict(of=L, y={nm: L.y(sky(nm), nm, s.k[nm], s.n[nm]) for nm in SKIES})
        return s.Y["y"]
    def mean(s, B, tie="both", which=None):
        """mean log M_w over the lenses for a fit B; which: also over those with a Wisconsin mass only"""
        o = [cols(tie, s.old[nm], s.new[nm], s.wis[nm]) @ B for nm in SKIES]; o = np.concatenate(o); g = np.isfinite(np.concatenate([s.wis[nm] for nm in SKIES])); return float(np.mean(o[g] if which == "wis" else o))
LENS = {c: Lens(c) for c in COLS}
def stack(s, B, a0, tie="both", dm=0., half=False, gm="new", rcut=1000., once=False, skies=SKIES, prow=None):
    """[row, ring x sky]: the law's light on weighed stars B plus gas; dm: dex added to the weighed mass"""
    o = []; T = table(rcut)
    for nm in skies:
        m = cols(tie, s.old[nm], s.new[nm], s.wis[nm]) @ B + dm; new = s.new[nm]
        if half: m = np.log10(.5 * 10 ** m + .5 * 10 ** new)
        p = m if gm == "none" else m + np.log10(1 + gas(m, s.red)) if gm == "weighed" else np.log10(10 ** m + gas(new, s.red) * 10 ** new); t = np.column_stack([light_of(None, p, None, math.log10(a0), r, T)[:, 0] for r in RINGS]); n = s.n[nm][:1] if once else s.n[nm]; o.append((n @ (s.w[nm] * t)) / (s.den[nm][:1] if once else s.den[nm]))
    return np.concatenate(o, 1) if once else np.concatenate(rows_of(o), 1)
def amp(Y, T, v): return (Y * T / v).sum(1) / (T * T / v).sum(1)

DD = {}
def gobetween(D, foot):
    """error of the weighed mass by go-between, per colour (dex); D: the weighed galaxies"""
    k = foot
    if DD.get("of") is not D: DD.clear(); DD["of"] = D                                            # held, so that no other table can take its place
    if k not in DD:
        y = weigh(D, FEET[foot]); DD[k] = {}
        for c in COLS: s = LENS[c]; B = {t: line(D, y, s.red, t)[0][0] for t in ("both", "old", "new", "wis")}; m = s.mean(B["both"]); d = [s.mean(B["old"], "old") - m, s.mean(B["new"], "new") - m, s.mean(B["wis"], "wis", "wis") - s.mean(B["both"], "both", "wis")]; DD[k][c] = max(.04, (max(d) - min(d)) / 2), d
    return DD[k]
def read(L, D, foot, col, a0=None, tie="both", h=4, keep=None, gi=GI, rings=None, skies=SKIES, full=False, dw=0., **kw):
    """A = light over law for one colour, with every part of its error in dex"""
    s = LENS[col]; a = a0 or FEET[foot]; B, ng = line(D, weigh(D, a, h, gi) + dw, s.red, tie, keep, NB); Yd = s.light(L); r = np.arange(NR) if rings is None else np.asarray(rings); ix = np.concatenate([q * NR + r for q in range(len(skies))]); Y = (np.concatenate([Yd[skies[0]]], 1) if len(skies) == 1 else np.concatenate(rows_of([Yd[nm] for nm in skies]), 1))[:, ix]; v = np.concatenate([s.v[nm] for nm in skies])[ix]
    st = lambda B, **q: stack(s, B, a, tie, skies=skies, **kw, **q); T = st(B[0])[:, ix]; A = amp(Y, T, v); la = np.log10(np.maximum(A, 1e-3)); one = lambda B, **q: math.log10(max(amp(Y[:1], st(B, once=True, **q)[:, ix], v)[0], 1e-3)); e = 1e-2
    gr = np.array([(one(B[0] + e * np.eye(len(B[0]))[i]) - one(B[0] - e * np.eye(len(B[0]))[i])) / 2 / e for i in range(len(B[0]))]); sw = float(np.std((B[1:] - B[0]) @ gr)); sl = spread(la, len(skies))[1]; gb = gobetween(D, foot)[col][0]; dm = lambda x: abs(one(B[0], dm=x) - one(B[0], dm=-x)) / 2
    o = dict(A=float(A[0]), la=float(la[0]), row=la, light=sl, weigh=sw, go=dm(gb), scale=dm(.03), cal=CAL / 2, n=ng, B=B[0], x2=float(((Y[0] - A[0] * T[0]) ** 2 / v).sum()), nu=len(v) - 1, ns=len(skies)); o["s"] = math.sqrt(sl ** 2 + sw ** 2 + o["go"] ** 2 + o["scale"] ** 2 + o["cal"] ** 2); o["p"] = float(chi2.sf(o["x2"], o["nu"]))
    if full: o["weigh_full"] = float(np.std([one(b) for b in B[1:201]]))
    return o
def word1(b, r):
    if max(b["s"], r["s"]) > LIM: return "CANNOT TELL"
    if min(b["p"], r["p"]) < .01: return "DOES NOT FIT"
    q = [x["la"] / x["s"] for x in (b, r)]; lo, hi = min(q) < -3, max(q) > 3; return "FAILS BOTH WAYS" if lo and hi else "FAILS LOW" if lo else "FAILS HIGH" if hi else "MEETS" if max(map(abs, q)) <= 2 else "BETWEEN"
def word2(b, r):
    sl = spread(r["row"] - b["row"], b["ns"])[1]; D = r["la"] - b["la"]; s = math.sqrt(sl ** 2 + sum(x["weigh"] ** 2 + x["go"] ** 2 for x in (b, r))); w = "DOES NOT FIT" if min(b["p"], r["p"]) < .01 else "ONE STORY" if abs(D) <= 2 * s and s <= LIM else "RED BENDS MORE" if D > 3 * s else "RED BENDS LESS" if D < -3 * s else "CANNOT TELL"; return D, s, w
def joint(L, D, col, foot="canonical"):
    """a0 at which light and motions agree"""
    s = LENS[col]; Y = np.concatenate([s.light(L)[nm][:1] for nm in SKIES], 1); v = np.concatenate([s.v[nm] for nm in SKIES]); f = lambda l: math.log10(max(amp(Y, stack(s, line(D, weigh(D, 10 ** l), s.red)[0][0], 10 ** l, once=True), v)[0], 1e-3)); lo, hi = -2., 1.5
    if f(lo) < 0 or f(hi) > 0: return float("nan"), float("nan")
    for _ in range(18): m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    l = (lo + hi) / 2; return l, abs((f(l + .05) - f(l - .05)) / .1)
no = lambda *a: [r for r in RINGS if r not in a]
def ROWS(D): return {"1 old mass alone as go-between": dict(tie="old"), "2 new mass alone": dict(tie="new"), "3 JAM table 5, spherical": dict(h=5), "4 JAM table 2, mass follows light": dict(h=2), "5 weighed galaxies above z 0.05": dict(keep=D["z"] > .05), "6 centrals only": dict(keep=D["psat"] < .5), "7 only the inner half heavy": dict(half=True), "8 no gas inside r": dict(gi=0.), "9 half the cold gas inside r": dict(gi=.5), "10 no gas in the light": dict(gm="none"), "11 gas from the weighed mass": dict(gm="weighed"), "12 without the innermost ring": dict(rings=no(0)), "13 without 190 to 300 kpc": dict(rings=no(5, 6)), "14 extra pull cut at 300 kpc": dict(rcut=300.), "15 KiDS alone": dict(skies=("kids",)), "16 DECADE alone": dict(skies=("new",))}
def reading(L, D, name):
    J = {}; P("CIG2, first program" + ("" if L.kind == "real" else ": NOTHING BELOW IS A RESULT, the light is planted") + ". A = light over the law's light on weighed stars plus gas; errors in dex of A"); P(f"weighed galaxies: blue {(~D['red']).sum()}, red {D['red'].sum()}; lenses: " + ", ".join(f"{c} {sum(len(LENS[c].k[nm]) for nm in SKIES):,}" for c in COLS))
    for foot in FEET:
        m = {c: read(L, D, foot, c, full=True) for c in COLS}; g = gobetween(D, foot); w = word1(m["blue"], m["red"]); d, sd, w2 = word2(m["blue"], m["red"]); P(); P(f"== {foot}, a0 {FEET[foot]:.3f}e-10")
        for c in COLS:
            x = m[c]; s = LENS[c]; mw, mo, mn = s.mean(x["B"]), *(np.mean(np.concatenate([getattr(s, q)[nm] for nm in SKIES])) for q in ("old", "new")); x["over"] = mw - mo, mw - mn
            P(f"   {c:4s}: A {x['A']:.3f}, log {x['la']:+.3f} +- {x['s']:.3f} ({x['la'] / x['s']:+.1f} errors) [light {x['light']:.3f}, weighing {x['weigh']:.3f} (drawn in full {x['weigh_full']:.3f}), go-between {x['go']:.3f}, scale {x['scale']:.3f}, shear {x['cal']:.3f}]; chi-square {x['x2']:.1f} for {x['nu']}, p {x['p']:.3f}; mean weighed over old {mw - mo:+.3f}, over new {mw - mn:+.3f} dex; go-betweens less main: old {g[c][1][0]:+.3f}, new {g[c][1][1]:+.3f}, Wisconsin {g[c][1][2]:+.3f}")
        P(f"   red less blue, weighed over catalogue: old {m['red']['over'][0] - m['blue']['over'][0]:+.3f}, new {m['red']['over'][1] - m['blue']['over'][1]:+.3f} dex"); P(f"   Q1 {w}; Q2 D {d:+.3f} +- {sd:.3f}: {w2}"); c1, c2 = [], []; J[foot] = dict(q1=w, q2=w2, D=d, sD=sd, **{c: {k: v for k, v in m[c].items() if k not in ("row", "B")} for c in COLS}, rows={})
        for lab, kw in ROWS(D).items():
            r = {c: read(L, D, foot, c, **kw) for c in COLS}; v = word1(r["blue"], r["red"]); e, se, v2 = word2(r["blue"], r["red"]); n1, n2 = max(r[c]["s"] for c in COLS) > LIM, se > LIM; P(f"   {lab:36s} blue {r['blue']['la']:+.3f} +- {r['blue']['s']:.3f} | red {r['red']['la']:+.3f} +- {r['red']['s']:.3f} | {'NO POWER' if n1 else v} | D {e:+.3f} +- {se:.3f} {'NO POWER' if n2 else v2}"); J[foot]["rows"][lab] = dict(blue=[r["blue"]["la"], r["blue"]["s"]], red=[r["red"]["la"], r["red"]["s"]], D=[e, se], q1=v, q2=v2)
            c1 += [lab] if not n1 and v != w else []; c2 += [lab] if not n2 and v2 != w2 else []
        P(f"   WORD Q1 {foot}: {w}" + (f", FRAGILE ({'; '.join(c1)})" if c1 else "")); P(f"   WORD Q2 {foot}: {w2}" + (f", FRAGILE ({'; '.join(c2)})" if c2 else "")); J[foot].update(fragile1=c1, fragile2=c2)
    P(); P("a0 at which light and motions agree (no word)"); J["joint"] = {}
    for c in COLS: l, sl = joint(L, D, c); s = J["canonical"][c]["s"] / sl if sl else float("nan"); P(f"   {c}: {10 ** l:.2f}e-10, log error {s:.3f} ({10 ** (l - s):.2f} to {10 ** (l + s):.2f})"); J["joint"][c] = [l, s]
    return J

# ---------------------------------------------------------------- planted truth
def plant(D, a0, up={"red": .30, "blue": .20}, noise=0., rg=None, onmass=False):
    """the same galaxies and lenses with known star masses: log M = new + up + 0.2 (old - new) by colour; motions from the law"""
    E = dict(D); y = D["new"] + np.where(D["red"], up["red"], up["blue"]) + .2 * (D["old"] - D["new"])
    for h in (2, 4, 5): b = 10 ** (y + (0 if rg is None or onmass else rg.normal(0, noise, len(y)))) / 2 + np.where(D["red"], 0., GI * gas(D["new"], D["red"]) * 10 ** D["new"]); gb = GN * b / D[f"r{h}"] ** 2; g = gb / 2 + np.sqrt(gb ** 2 / 4 + gb * a0 * A1K); E[f"M{h}"] = g * D[f"r{h}"] ** 2 / GN * (10 ** rg.normal(0, noise, len(y)) if onmass else 1.)
    return E
def planted_light(a0, noise, up={"red": .30, "blue": .20}):
    put = {}
    for nm in SKIES:
        put[nm] = np.zeros((sky(nm).n, NR))
        for c in COLS: s = LENS[c]; p = np.log10(10 ** (s.new[nm] + up[c] + .2 * (s.old[nm] - s.new[nm])) + gas(s.new[nm], s.red) * 10 ** s.new[nm]); put[nm][s.k[nm]] = np.column_stack([light_of(None, p, None, math.log10(a0), r, table())[:, 0] for r in RINGS])
    return Light("made", put, noise)
def checks():
    D = manga(); P(f"the table's radii and masses times {np.median(D['dist']):.4f} (H0 70, matter 0.3)"); P(f"CIG2 checks. Weighed galaxies: blue {(~D['red']).sum()}, red {D['red'].sum()} (both masses, old mass 10.4 to 11.8)"); ok = True
    for foot, a in FEET.items():
        E = plant(D, a); L = planted_light(a, False); rg = np.random.default_rng(3); N = [plant(D, a, noise=.15, rg=rg) for _ in range(120)]; NM = [plant(D, a, noise=.15, rg=rg, onmass=True) for _ in range(120)]
        for c in COLS:
            s = LENS[c]; t = np.mean(np.concatenate([s.new[nm] + dict(red=.30, blue=.20)[c] + .2 * (s.old[nm] - s.new[nm]) for nm in SKIES])); d = np.array([s.mean(line(F, weigh(F, a), s.red)[0][0]) - t for F in N]); x = read(L, E, foot, c); l, _ = joint(L, E, c); ok &= ck(abs(d.mean()) < .01, f"(a) {foot} {c}: planted stars come back {d.mean():+.4f} dex off (120 draws of 0.15 dex; single draws scatter {d.std():.3f})"); w = np.array([s.mean(line(F, weigh(F, a), s.red)[0][0]) - t for F in NM]); P(f"     (a) {foot} {c}: with the noise on the mass the motions show {w.mean():+.4f} +- {w.std() / len(w) ** .5:.4f} dex (amendment A2, 2)"); ok &= ck(abs(x["la"]) < .005 and abs(l - math.log10(a)) < .01, f"(a) {foot} {c}: planted light gives log A {x['la']:+.4f}, joint a0 off by {l - math.log10(a):+.4f} dex")
    X = Light("cross")
    for c in COLS:
        s = LENS[c]; a = FEET["canonical"]; B = line(D, weigh(D, a), s.red)[0][0]; T = stack(s, B, a); v = np.concatenate([s.v[nm] for nm in SKIES]); q, e = spread(amp(np.concatenate(rows_of([s.light(X)[nm] for nm in SKIES]), 1), T, v), 2); ok &= ck(abs(q) < 2.5 * e, f"(b) cross shear, {c}: {q:+.3f} +- {e:.3f}")
    y = weigh(D, FEET["canonical"], gi=0.); k = (D["old"] > 10.8) & (D["old"] < 11.4); want = dict(red=(2.08,), blue=(1.42, 1.56))
    for c in COLS: s = LENS[c]; g = k & (D["red"] == s.red); e = (y - D["old"])[g]; e = e[np.abs(e - np.median(e)) < 4 * 1.48 * np.median(np.abs(e - np.median(e)))]; W = np.mean(10 ** (e / 2)) ** 2; ck(min(abs(math.log10(W / x)) for x in want[c]) < .06, f"(c) weighed over old mass, canonical, no gas, 10.8 to 11.4, {c}: {W:.2f} +- {W * e.std() / math.sqrt(len(e)) * L10:.2f} from {len(e)} (earlier lanes: {' and '.join(map(str, want[c]))})")
    a = FEET["canonical"]; E = plant(D, a); L = planted_light(a, True)
    for c in COLS: x, z = read(L, E, "canonical", c), read(L, E, "canonical", c, dw=math.log10(1.6)); ck(x["la"] - z["la"] > .08, f"(d) weighed masses times 1.6, {c}: log A {x['la']:+.3f} to {z['la']:+.3f}")
    u, v = read(L, E, "canonical", "blue"), read(L, E, "canonical", "red"); sw = {}
    for c in COLS: s = LENS[c]; B = line(E, weigh(E, a), not s.red)[0][0]; Y = np.concatenate([s.light(L)[nm][:1] for nm in SKIES], 1); sw[c] = math.log10(amp(Y, stack(s, B, a, once=True), np.concatenate([s.v[nm] for nm in SKIES]))[0])
    P(f"     (d) colours' weighing exchanged: D {v['la'] - u['la']:+.3f} to {sw['red'] - sw['blue']:+.3f}; errors on planted light with noise: blue {u['s']:.3f}, red {v['s']:.3f} (line {LIM})"); P("ALL OF (a) AND (b) PASS" if ok else "(a) OR (b) FAILS: NO READING")
if __name__ == "__main__":
    m = sys.argv[1]; name = dict(checks="cig2_checks", planted="cig2_PLANTED", final="cig2_final")[m]
    if m == "checks": checks()
    else:
        if m == "final" and (os.path.exists(os.path.join(ME, name + ".out")) or "ALL OF (a) AND (b) PASS" not in open(os.path.join(ME, "cig2_checks.out")).read()): raise SystemExit("the reading exists already, or the checks have not passed")
        D = manga(); J = reading(Light("real"), D, name) if m == "final" else reading(planted_light(FEET["canonical"], True), plant(D, FEET["canonical"], noise=.15, rg=np.random.default_rng(1)), name); json.dump(J, open(os.path.join(ME, name + ".json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))
    P(f"{time.time() - T0:.0f} s"); P("CIG2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(os.path.join(ME, name + ".out"), "w").write("\n".join(OUT) + "\n")

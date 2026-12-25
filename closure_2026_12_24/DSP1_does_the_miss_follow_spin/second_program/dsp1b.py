"""DSP1, second program, written without sight of the first. Does the law's miss at a disc's last ring go with spin or with gas share?
python3 -W ignore -B dsp1b.py layout            my own gas layout, checked against the lane's; no speed read
python3 -W ignore -B dsp1b.py set FOOT          sets the strength of the made-up losses; no speed read
python3 -W ignore -B dsp1b.py sky FOOT CAUSE    made-up skies of one cause; no speed read
python3 -W ignore -B dsp1b.py lines             my lines from all skies
python3 -W ignore -B dsp1b.py read FOOT [CAUSE] with a cause: a dry run on invented speeds, writes nothing. Without: the one reading; refuses to run if SEAL.json does not match; then "join"
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, hashlib; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
from scipy.special import i0e, i1e, k0e, k1e
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(HERE, "..", "..", "..", "_external_data")
G = 4.30091e-6; A0 = dict(canonical=2888.194, alt=3486.816); L10 = np.log10; NS = 80; KNOWN = -0.055; U = 0.8
NOSPIN = ["law", "full", "kinkA", "kinkB", "kinkC", "kinkD", "gas", "gas_badsize", "gas_neard"]; TURN = ["turn0", "turn1", "turn2", "turn2_badsize", "turn2_weak", "turn2_strong"]; HALO = ["haloS", "haloB"]; ORDER = NOSPIN + TURN[:4] + HALO + TURN[4:]          # ORDER only fixes the seeds
END = "DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."

# ---------- pulls ----------
_lu = np.linspace(-3, 3, 1500); _y = 10 ** _lu / 2; _T = L10(2 * _y ** 2 * (i0e(_y) * k0e(_y) - i1e(_y) * k1e(_y)))          # thin exponential disc: v^2 R / (G M) against r / R
def disc(r, R): return G * 10 ** np.interp(L10(r / R), _lu, _T) / R          # v^2 per sun
def gas(r, h, q): n = 1 - q * U ** 2; return (disc(r, h) - q * U ** 2 * disc(r, U * h)) / n          # exponential disc less a shorter one: a disc with a hole
def law(b, r, a0): return .5 * (b + np.sqrt(b * b + 4 * a0 * r * b))
def turned(b, r, a0, B): c = 1 - B; gN = b / r; k = a0 * (1 - c) - c * gN; return r * (-k + np.sqrt(k * k + 4 * c * gN * a0)) / (2 * c)
_u, _w = np.polynomial.laguerre.laggauss(10); _w2 = _w * _u ** 2
def spin(ms, mg, R, h, q, fb, a0, parts=False):
    """log10 spin per ordinary mass, with the law's own speeds; exponential star disc, bulge without spin, gas disc with a hole"""
    e = lambda z: np.asarray(z, float)[..., None]; Ms, Mg = 10 ** e(ms), 10 ** e(mg)
    def L(H):
        r = e(H) * _u; b = Ms * ((1 - e(fb)) * disc(r, e(R)) + e(fb) * G / (r + .1 * e(R))) + Mg * gas(r, e(h), e(q)); return (np.sqrt(law(np.maximum(b, 1.), r, a0)) * _w2).sum(-1)
    js = R * L(R); jg = (h * L(h) - q * U ** 3 * h * L(U * h)) / (1 - q * U ** 2); Ms, Mg = Ms[..., 0], Mg[..., 0]; j = L10((Ms * (1 - fb) * js + Mg * jg) / (Ms + Mg)); return (j, L10(js), L10(jg)) if parts else j

# ---------- store ----------
def store(speeds=False):
    Z = np.load(os.path.join(EXT, "rgo1_rings.npz")); D = {k: Z[k] for k in Z.files if k != "V" or speeds}; Y = np.load(os.path.join(EXT, "dsp1_layout.npz")); D["fb"] = Y["fb"]; D["amean"] = (Y["a"] * Y["w"]).sum(1); D["gg"] = Y["g"]
    n = len(D["ms"]); D["lastring"] = np.array([np.where(D["id"] == j)[0][-1] for j in range(n)]); D["prev"] = D["lastring"] - 1; mid = np.full(n, -1)
    for j in range(n):
        k = np.where((D["id"] == j) & (D["r"] >= D["Rd"][j]) & (D["r"] <= .5 * D["last"][j]))[0]
        if len(k): mid[j] = k[(len(k) - 1) // 2]
    D["mid"] = mid; D["mb"] = L10(10 ** D["ms"] + 10 ** D["mg"]); f = os.path.join(EXT, "dsp1b_layout.npz")
    if os.path.exists(f): Q = np.load(f); D["h"], D["q"] = Q["h"], Q["q"]
    return D
def lay():
    D = store(); n = len(D["ms"]); h, q, bad = np.zeros(n), np.zeros(n), np.zeros(n); H = 10 ** np.linspace(L10(.06), L10(1.2), 140); Q = np.array([0, .25, .5, .75, 1.])
    for j in range(n):
        k = D["id"] == j; r, y = D["r"][k], D["gs"][k] / 10 ** D["mg"][j]; T = gas(r[None, None], (H * D["last"][j])[None, :, None], Q[:, None, None]); c = ((T - y) ** 2).sum(-1); a, b = np.unravel_index(np.argmin(c), c.shape); h[j], q[j] = H[b] * D["last"][j], Q[a]; bad[j] = np.abs(T[a, b] - y).max() / max(y.max(), 1e-12)
    np.savez(os.path.join(EXT, "dsp1b_layout.npz"), h=h, q=q, bad=bad); ok = good(D); m = 2 * h * (1 - q * U ** 3) / (1 - q * U ** 2) / D["last"]; d = L10(m / D["amean"])
    print("gas layout: worst ring missed by, share of its top, 50/84/95 per cent", np.round(np.percentile(bad[ok], (50, 84, 95)), 3))
    for s, w in enumerate(("SPARC", "Apertif", "WALLABY")): p = ok & (D["src"] == s); print(w, "log mean gas radius, mine less the lane's: 16/50/84", np.round(np.percentile(d[p], (16, 50, 84)), 3), "at the edge of my range:", int((p & ((h / D["last"] < .062) | (h / D["last"] > 1.19))).sum()))
def good(D, mb=None): return ((D["mb"] if mb is None else mb) >= 9) & (D["inc"] >= 30) & (D["inter"] == 0)

# ---------- fit: biweight with a fixed starting scale, many skies at once ----------
def wmed(v, w): i = np.argsort(v, -1); c = np.cumsum(np.take_along_axis(w, i, -1), -1); k = (c >= .5 * c[..., -1:]).argmax(-1); return np.take_along_axis(np.take_along_axis(v, i, -1), k[..., None], -1)[..., 0]
def solve(X, y, w): Xw = np.swapaxes(X * w[..., None], 1, 2); A = Xw @ X; return np.linalg.solve(A + 1e-10 * np.eye(X.shape[2]) * np.trace(A, axis1=1, axis2=2)[:, None, None], Xw @ y[..., None])[..., 0]
def fit(X, y, var, use):
    """X (S,n,p), y, var, use (S,n); use may hold how often a disc is drawn"""
    w0 = use / var; y = np.where(use > 0, y, 0.); X = np.where(use[..., None] > 0, X, 0.); b = solve(X, y, w0); sd = np.sqrt(var)
    for it in range(12): z = (y - np.einsum("sni,si->sn", X, b)) / sd; sc = 1.4826 * wmed(np.abs(z), use)[:, None]; a = np.abs(z) / sc; b = solve(X, y, w0 * np.minimum(1, 1.345 / np.maximum(a, 1e-9)))
    for it in range(25): z = (y - np.einsum("sni,si->sn", X, b)) / sd / sc; b = solve(X, y, w0 * np.clip(1 - (z / 4.685) ** 2, 0, None) ** 2 + 1e-12 * w0)
    return b
def usual(v, m, use):          # v less its usual value at that mass (square curve)
    c = np.average(m, axis=-1, weights=use)[..., None]; P = np.stack([np.ones_like(m), m - c, (m - c) ** 2], -1); return v - np.einsum("...i,...i->...", P, solve(P, v, use)[:, None, :])

# ---------- the same reading for made-up and real discs ----------
ROWS = ["all", "new", "fresh", "SPARC", "old", "m9.5", "tilt45-75", "no bulge", "near D", "curve", "full", "last out", "inside", "edge-inside", "split"]
def reading(D, ms, mg, R, h, st, gs, lV, f, draws=None, rows=ROWS, j=None, keep=None):
    """all arrays (S, discs) or (S, rings); lV = log10 speed; gives for each row cj, cx beside spin, cx alone (split: slope on stars' size, on gas extent)"""
    a0 = A0[f]; S = len(ms); r = D["r"]; mb = L10(10 ** ms + 10 ** mg); use = np.broadcast_to(good(D, mb) if keep is None else keep, mb.shape).astype(float); use = use if draws is None else use * draws
    b = np.maximum(st + gs, 1.); m = lV - .5 * L10(law(b, r, a0)); sh = D["shc" if f == "canonical" else "sha"]; e = D["lastring"]; z = usual(spin(ms, mg, R, h, D["q"], D["fb"], a0) if j is None else j, mb, np.maximum(use, 1e-9)); x = usual(mg - ms, mb, np.maximum(use, 1e-9)); lR = usual(L10(R), mb, np.maximum(use, 1e-9)); lh = usual(L10(h), mb, np.maximum(use, 1e-9))
    lg = L10(b / r)[:, e]; ef = np.clip(D["eV"][e] / np.sqrt(law(np.maximum(D["st"][e] + D["gs"][e], 1), r[e], a0)), .01, .3)
    var = .06 ** 2 + .1886 * (ef ** 2 + (np.radians(D["ei"]) / np.tan(np.radians(np.clip(D["inc"], 5, 88)))) ** 2 + .25 * D["eD"] ** 2); var = np.broadcast_to(var, mb.shape); one = np.ones(S)[:, None]
    lev = [np.broadcast_to((D["src"] == k).astype(float), mb.shape) for k in (0, 1, 2)]; dm = mb - 10; new = D["new"] == 1; O = {}
    def go(y, u, extra=()):
        L_ = [l for l in lev if (l * u).sum() > 0]; base = L_ + [dm, dm ** 2] + list(extra); full = fit(np.stack(base + [x, z], -1), y, var, u); al = fit(np.stack(base + [x], -1), y, var, u); return np.stack([full[:, -1], full[:, -2], al[:, -1]], -1)
    kn = np.percentile(lg[:, good(D)], (15, 38, 62, 85)); hinge = [lg - kn[0]] + [np.maximum(lg - k, 0) for k in kn[1:]]; hasmid = D["mid"] >= 0; inside = np.where(hasmid, m[:, D["mid"]], 0.); prev = np.where(np.isfinite(D["prev"]), m[:, D["prev"]], 0.)
    sub = {"all": 1, "new": new, "fresh": D["src"] > 0, "SPARC": D["src"] == 0, "old": ~new, "m9.5": mb >= 9.5, "tilt45-75": (D["inc"] >= 45) & (D["inc"] <= 75), "no bulge": D["fb"] <= .02, "near D": D["eD"] <= .161}
    for w in rows:
        if w in sub: O[w] = go(m[:, e], use * sub[w])
        elif w == "curve": O[w] = go(m[:, e], use, hinge)
        elif w == "full": O[w] = go(m[:, e] - sh[e], use)
        elif w == "last out": O[w] = go(prev, use)
        elif w == "inside": O[w] = go(inside, use * hasmid)
        elif w == "edge-inside": O[w] = go(m[:, e] - inside, use * hasmid)
        elif w == "split": q = fit(np.stack(lev + [dm, dm ** 2, x, lR, lh], -1), m[:, e], var, use); O[w] = np.stack([q[:, -2], q[:, -1], q[:, -3]], -1)
    return O

# ---------- made-up skies ----------
def halo(ms, mb, r, rng, tied):
    """ordinary halo of cold dark energy: Moster 2013 halo mass from stars (or from all ordinary matter at the usual gas share), Dutton and Maccio 2014 concentration; own scatter"""
    lM = np.linspace(9.5, 15, 600); x = 10 ** (lM - 11.59); lm = lM + L10(2 * .0351 / (x ** -1.376 + x ** .608)); v = ms if tied == "S" else mb - tied_gas(mb)
    M = np.interp(v, lm, lM) + rng.normal(0, .15, ms.shape); c = 10 ** (.905 - .101 * (M - 12 + L10(.7)) + rng.normal(0, .11, ms.shape)); return M, c
def tied_gas(mb): return L10(1 + 10 ** (-.55 * (mb - 9.7)))          # usual log(all / stars) at that mass
def sky(D, f, cause, rng, S, k):
    """listed traits, pulls and speeds of S made-up skies"""
    a0 = A0[f]; r0, i = D["r"], D["id"]; n = len(D["ms"]); sp = D["src"] == 0; bad = 2. if "badsize" in cause else 1.; near = .5 if "neard" in cause else 1.; N = lambda s, shape=(S, n): rng.normal(0, 1, shape) * s
    sD = L10(1 + D["eD"]) * near; eS, eG, eR, eH = .12, .07, np.where(sp, .05, .08) * bad, np.where(sp, .05, .10); ok = good(D); mb0 = D["mb"]; P = np.polyfit
    x0 = D["mg"] - D["ms"]; res = {}
    def shrink(v, ve): p = P(mb0[ok], v[ok], 2); d = v - np.polyval(p, mb0); vt = np.var(d[ok]); return p, d * np.sqrt(np.clip(1 - ve / vt, .3, 1))
    mt = mb0[ok].mean() + (mb0 - mb0[ok].mean()) * np.sqrt(np.clip(1 - (4 * sD ** 2 + .08 ** 2) / np.var(mb0[ok]), .3, 1)); (px, dx), (pR, dR), (ph, dh) = shrink(x0, eS ** 2 + eG ** 2), shrink(L10(D["Rd"]), eR ** 2 + .16 * sD ** 2), shrink(L10(D["h"]), eH ** 2 + .04 * sD ** 2)
    xt = np.polyval(px, mt) + dx; msT = mt - L10(1 + 10 ** xt); mgT = msT + xt; RT, hT = 10 ** (np.polyval(pR, mt) + dR), 10 ** (np.polyval(ph, mt) + dh)
    dD = N(sD); ms, mg, R, h = msT + 2 * dD + N(eS), mgT + 2 * dD + N(eG), RT * 10 ** (dD + N(eR)), hT * 10 ** (dD + N(eH)); q = D["q"][i]; dres = D["gs"] / 10 ** D["mg"][i] - gas(r0, D["h"][i], q)
    F0 = disc(r0, D["Rd"][i]); pull = lambda r, a, b, R_, h_: (D["st"] * 10 ** (a[..., i] - D["ms"][i]) * disc(r, R_[..., i]) / F0, 10 ** b[..., i] * (gas(r, h_[..., i], q) + dres))
    rt = r0 * 10 ** -dD[:, i]; sT, gT = pull(rt, msT, mgT, RT, hT); b = np.maximum(sT + gT, 1.); st, gs = pull(r0, ms, mg, R, h); u = r0 / D["last"][i]; ONE = np.ones((1, n)); lgN = L10(b / rt); med = np.median(L10(np.maximum(D["st"] + D["gs"], 1) / r0)[D["lastring"]][ok]); K = .06
    if cause.startswith("turn"): z = usual(spin(msT, mgT, RT, hT, D["q"], D["fb"], a0)[None], mt[None], ok[None] + 1e-9)[0]; B = np.minimum(.95, k * 10 ** (2 * z[i]) * u ** int(cause[4])); lv = .5 * L10(turned(b, rt, a0, B))
    elif cause.startswith("halo"):
        M, c = halo(np.broadcast_to(msT, (S, n)), np.broadcast_to(mt, (S, n)), rt, rng, cause[4]); r2 = (G * 10 ** M / (100 * .07 ** 2)) ** (1 / 3); y = c[:, i] * rt / r2[:, i]; mu = lambda t: np.log1p(t) - t / (1 + t); lv = .5 * L10(b + G * 10 ** M[:, i] * mu(y) / mu(c[:, i]) / rt)
    else:
        lv = .5 * L10(law(b, rt, a0))
        if cause.startswith("gas"): lv = lv + k * dx[i] * u ** 2
        if cause == "full": lv = lv + D["shc" if f == "canonical" else "sha"]
        if cause == "kinkA": lv = lv - K * np.maximum(med - lgN, 0)
        if cause == "kinkB": lv = lv + K * np.maximum(med - lgN, 0)
        if cause == "kinkC": lv = lv - K * np.maximum(lgN - med, 0)
        if cause == "kinkD": lv = lv + K * np.maximum(lgN - med, 0)
    it = np.clip(D["inc"] + N(D["ei"]), 12, None); it = np.where(it > 90, 180 - it, it); lv = lv + (L10(np.sin(np.radians(it))) - L10(np.sin(np.radians(D["inc"]))))[:, i] + N(.03)[:, i] + (N(.02) * (rng.random((S, n)) < .5) + N(.12) * (rng.random((S, n)) < .05))[:, i] * u ** 2
    ef = np.clip(D["eV"] / np.sqrt(law(np.maximum(D["st"] + D["gs"], 1), r0, a0)), .015, .3); lv = lv + .4343 * N(ef, lv.shape) + L10(1 - rng.uniform(0, .06, (S, 1)) * np.minimum(D["beam"][i] / r0, 1.5)); return ms, mg, R, h, st, gs, lv
def strengths(): p = os.path.join(HERE, "dsp1b_strength.json"); return json.load(open(p)) if os.path.exists(p) else {}
def setk(f):
    D = store(); P = strengths(); P[f] = {}
    for c, g in (("gas", (-.03, -.12)), ("turn0", (.05, .4)), ("turn1", (.05, .4)), ("turn2", (.05, .4))):
        F = lambda k: reading(D, *sky(D, f, c, np.random.default_rng(77), 24, k), f, rows=["all"])["all"][:, 2].mean() - KNOWN
        a, b = g; Fa, Fb = F(a), F(b)
        for _ in range(4):
            k = a - Fa * (b - a) / (Fb - Fa); k = min(k, -.001) if c == "gas" else float(np.clip(k, .002, .9)); Fk = F(k); (a, Fa, b, Fb) = (k, Fk, b, Fb) if abs(Fa) > abs(Fb) else (a, Fa, k, Fk)
            if abs(Fk) < .001: break
        P[f][c] = round(float(k), 4); print(f, c, "strength", P[f][c], "gives gas share alone", round(Fk + KNOWN, 4), flush=True)
    json.dump(P, open(os.path.join(HERE, "dsp1b_strength.json"), "w"), indent=1)
def skies(f, c):
    D = store(); k = strengths()[f].get(c.split("_")[0], 0.) * (.75 if "weak" in c else 1.3 if "strong" in c else 1.); seed = 1000 * (list(A0).index(f) + 1) + ORDER.index(c); rng = np.random.default_rng(seed); O = []
    for part in range(4): O.append(reading(D, *sky(D, f, c, rng, NS // 4, k), f))
    np.savez(os.path.join(EXT, f"dsp1b_part_{f}_{c}.npz"), **{w: np.concatenate([o[w] for o in O]) for w in ROWS}); a = np.concatenate([o["all"] for o in O]); print(f, c, "cj, cx beside, cx alone", np.round(a.mean(0), 3), "+-", np.round(a.std(0), 3))
def lines():
    out = {}; pr = []
    say = lambda *a: (pr.append(" ".join(str(q) for q in a)), print(*a))
    for f in A0:
        Z = {c: np.load(os.path.join(EXT, f"dsp1b_part_{f}_{c}.npz")) for c in NOSPIN + TURN + HALO}; out[f] = {}; say("\n" + f + ": row, kindest cause without spin (mean, spread), no-spin line, turning range, ordinary halos 95 %, right word if spin / if gas, votes")
        for w in ROWS:
            cj = {c: (Z[c][w][:, 0].mean(), Z[c][w][:, 0].std()) for c in NOSPIN}; kc = min(cj, key=lambda c: cj[c][0] - 2.33 * cj[c][1]); ln = cj[kc][0] - 2.33 * cj[kc][1]; T = np.concatenate([Z[c][w][:, 0] for c in TURN]); lo, hi = np.percentile(T, (2.5, 97.5)); H = np.concatenate([Z[c][w][:, 0] for c in HALO])
            W = lambda v: word(v, ln, lo, hi); rs = np.mean([W(v) in ("FOLLOWS SPIN", "STEEPER THAN A TURNING CHARGE", "SPIN HAS A PART") for v in T]); g = np.concatenate([Z[c][w][:, 0] for c in NOSPIN if c.startswith("gas")]); rg = np.mean([W(v) == "DOES NOT FOLLOW SPIN" for v in g]); ct = np.mean([W(v) == "CANNOT TELL" for v in g])
            sep = np.mean([v <= ln for v in g]); out[f][w] = dict(kind=kc, causes={c: [round(float(q), 4) for q in cj[c]] for c in NOSPIN}, line=round(float(ln), 4), lo=round(float(lo), 4), hi=round(float(hi), 4), tmean=round(float(T.mean()), 4), tsd=round(float(T.std()), 4), halo=[round(float(q), 4) for q in np.percentile(H, (2.5, 50, 97.5))], right_spin=round(float(rs), 3), right_gas=round(float(rg), 3), cannot_gas=round(float(ct), 3), votes=bool(rs >= .75 and rg >= .75), cx={c: [round(float(q), 4) for q in (Z[c][w][:, 1].mean(), Z[c][w][:, 1].std(), Z[c][w][:, 2].mean(), Z[c][w][:, 2].std())] for c in NOSPIN + TURN + HALO})
            o = out[f][w]; say(f"{w:12s} {kc:12s} {cj[kc][0]:+.3f} {cj[kc][1]:.3f} | {ln:+.3f} | {lo:+.3f} to {hi:+.3f} | {o['halo'][0]:+.3f} to {o['halo'][2]:+.3f} | {100 * rs:.0f} % / {100 * rg:.0f} % | {'votes' if o['votes'] else 'no vote'}")
    json.dump(out, open(os.path.join(HERE, "dsp1b_lines.json"), "w"), indent=1); say("\n" + END); open(os.path.join(HERE, "dsp1b_lines.out"), "w").write("\n".join(pr) + "\n")
def word(v, ln, lo, hi):
    if v <= ln: return "STEEPER THAN A TURNING CHARGE" if v < lo else "FOLLOWS SPIN" if v <= hi else "SPIN HAS A PART"
    return "DOES NOT FOLLOW SPIN" if v > hi else "CANNOT TELL"
LANE = {"FOLLOWS SPIN": "SPIN CARRIES IT", "STEEPER THAN A TURNING CHARGE": "SPIN CARRIES IT (steeper than a turning charge)", "SPIN HAS A PART": "SPIN HAS A PART", "CANNOT TELL": "CANNOT TELL", "DOES NOT FOLLOW SPIN": "SPIN DOES NOT CARRY IT"}

# ---------- the one reading ----------
def sealed():
    s = json.load(open(os.path.join(HERE, "SEAL.json"))); h = {k: hashlib.sha256(open(os.path.join(HERE, k), "rb").read()).hexdigest() for k in s["sha256"]}; assert h == s["sha256"], "SEAL does not match"; return s
def read(foot, dry=None):
    s = dict(utc="dry") if dry else sealed(); D = store(not dry)
    if dry: D["V"] = 10 ** sky(D, "canonical", dry, np.random.default_rng(1), 1, strengths()["canonical"].get(dry, 0.))[-1][0]          # invented speeds, to test the program; nothing is written
    Q = json.load(open(os.path.join(HERE, "dsp1b_lines.json"))); pr = []; out = dict(sealed=s["utc"]); n = len(D["ms"]); rng = np.random.default_rng(5); ok = good(D); NB = 400
    say = lambda *a: (pr.append(" ".join(str(q) for q in a)), print(*a)); draws = rng.multinomial(ok.sum(), np.ones(ok.sum()) / ok.sum(), NB); dr = np.zeros((NB, n)); dr[:, ok] = draws; dr = np.concatenate([ok[None].astype(float), dr])
    say("DSP1 second program, the one reading. Discs:", int(ok.sum()), "new:", int((ok & (D["new"] == 1)).sum())); T = lambda v: np.broadcast_to(v, (NB + 1,) + np.shape(v)); lV = L10(D["V"])
    def run(f, rows=ROWS, dms=0., dmg=0., R=None, st=None, j=None, keep=None, h=None):
        ms, mg = D["ms"] + dms, D["mg"] + dmg; R = D["Rd"] if R is None else R; h = D["h"] if h is None else h; st = D["st"] * 10 ** dms if st is None else st
        k = (ok if keep is None else keep & ok); j = spin(ms, mg, R, h, D["q"], D["fb"], A0[f]) if j is None else j; o = [reading(D, *(np.broadcast_to(v, (len(d),) + np.shape(v)) for v in (ms, mg, R, h, st, D["gs"] * 10 ** dmg, lV)), f, draws=d, rows=rows, j=np.broadcast_to(j, (len(d), n)), keep=k) for d in np.array_split(dr, 8)]
        return {w: (lambda a: (a[0], .7413 * (np.percentile(a[1:], 75, 0) - np.percentile(a[1:], 25, 0)), a[1:].std(0)))(np.concatenate([q[w] for q in o])) for w in rows}
    for f in (foot,):
        A = run(f); out[f] = {}; say("\n" + f + ": row | cj | gas share beside spin | gas share alone | no-spin line | turning range | word | votes")
        def show(w, v, lw, same=False):
            c, e, e2 = v; L = Q[f][lw]; er = max(e[0], .5 * (e[0] + e2[0])); ln = min(L["causes"][c_][0] - 2.33 * max(L["causes"][c_][1], er) for c_ in NOSPIN); lo, hi = L["lo"], L["hi"]
            if er > L["tsd"]: lo, hi = min(lo, L["tmean"] - 1.96 * er), max(hi, L["tmean"] + 1.96 * er)
            W = word(c[0], ln, lo, hi); out[f][w] = dict(cj=[round(float(c[0]), 4), round(float(er), 4)], cx_beside=[round(float(c[1]), 4), round(float(e[1]), 4)], cx_alone=[round(float(c[2]), 4), round(float(e[2]), 4)], line=round(float(ln), 4), range=[round(float(lo), 4), round(float(hi), 4)], word=W, votes=bool(L["votes"] or same))
            say(f"{w:16s} | {c[0]:+.3f} +- {er:.3f} | {c[1]:+.3f} +- {e[1]:.3f} | {c[2]:+.3f} +- {e[2]:.3f} | {ln:+.3f} | {lo:+.3f} to {hi:+.3f} | {W} | {'votes' if L['votes'] or same else 'no vote'}"); return W
        for w in ROWS[:-1]: show(w, A[w], w)
        c, e, _ = A["split"]; out[f]["split"] = dict(size=[float(c[0]), float(e[0])], gas_extent=[float(c[1]), float(e[1])], cx=[float(c[2]), float(e[2])]); say(f"split: slope on the stars' disc length {c[0]:+.3f} +- {e[0]:.3f}, on the gas's extent {c[1]:+.3f} +- {e[1]:.3f}, gas share {c[2]:+.3f} +- {e[2]:.3f}")
        im = np.isfinite(D["Rdi"]); idok = np.array([np.isfinite(D["sti"][D["id"] == j]).all() for j in range(n)]) & im; Ri = np.where(im, D["Rdi"], D["Rd"]); sti = np.where(np.isfinite(D["sti"]), D["sti"], D["st"]); hl = D["amean"] * D["last"] / 2; q = D["q"]; hl = hl * (1 - q * U ** 2) / (1 - q * U ** 3)
        for w, kw in (("stars +0.15", dict(dms=.15)), ("stars -0.15", dict(dms=-.15)), ("gas +0.15", dict(dmg=.15)), ("image discs", dict(R=Ri, st=sti, keep=idok)), ("lane's gas rings", dict(h=hl))): show(w, run(f, rows=["all"], **kw)["all"], "all", True)          # the main reading with one input changed: always votes
        W = out[f]["all"]["word"]; ca, ea = out[f]["all"]["cx_alone"]; LW = LANE[W] if ca < -2 * ea else "NO TREND TO EXPLAIN"; other = [w for w, o in out[f].items() if isinstance(o, dict) and o.get("votes") and o["word"] not in (W, "CANNOT TELL") and w not in ("all", "inside")]; out[f]["lane_word"] = LW; out[f]["fragile"] = other; say(f"WORD, {f}: {LW}" + ("; FRAGILE, against it: " + ", ".join(other) if other else "; not fragile"))
        # attack: noisy spin. Image lengths as a second measure of the same size
        fr = (D["src"] > 0) & idok & ok; mb = D["mb"]; s1, s2 = spin(D["ms"], D["mg"], D["Rd"], D["h"], q, D["fb"], A0[f]), spin(D["ms"], D["mg"], Ri, D["h"], q, D["fb"], A0[f]); u = fr[None].astype(float) + 1e-9; z1, z2 = usual(s1[None], mb[None], u)[0][fr], usual(s2[None], mb[None], u)[0][fr]; rel = np.cov(z1, z2); out[f]["reliability"] = float(rel[0, 1] / rel[0, 0]); say(f"fresh discs with both lengths: {int(fr.sum())}; spread of spin at one mass {z1.std():.3f}, listed against image {np.std(z1 - z2):.3f}, share of the listed spread that both share {rel[0, 1] / rel[0, 0]:.2f}")
    say("\n" + END)
    if dry: return
    json.dump(out, open(os.path.join(EXT, f"dsp1b_read_{foot}.json"), "w"), indent=1); open(os.path.join(EXT, f"dsp1b_read_{foot}.out"), "w").write("\n".join(pr[:-1]) + "\n")
def join():
    sealed(); J = {}; o = []
    for f in A0: J.update(json.load(open(os.path.join(EXT, f"dsp1b_read_{f}.json")))); o.append(open(os.path.join(EXT, f"dsp1b_read_{f}.out")).read())
    json.dump(J, open(os.path.join(HERE, "dsp1b.json"), "w"), indent=1); open(os.path.join(HERE, "dsp1b.out"), "w").write("\n".join(o) + "\n" + END + "\n"); print("joined")
if __name__ == "__main__":
    a = sys.argv[1:]; dict(layout=lay, set=setk, sky=skies, lines=lines, read=read, join=join)[a[0]](*a[1:])

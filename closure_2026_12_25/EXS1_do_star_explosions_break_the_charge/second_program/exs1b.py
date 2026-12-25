"""EXS1, second program (blind): do exploding stars break calm charge, so that star-rich discs pull more?
Written from the rules page and the data stores alone; no line, output or number of the first program was opened.
Borrowed (copied) from SRT1's second program after its own checks there: which rings are inner, 0.7 and last, the gas share, the inner weighing, listed errors, the two halo recipes, the robust fit.
From OSW1's second program: the edge's slope on reach. My own: the clouds of broken charge, the fit with them, zeros, errors, lines, companions with clouds, light with clouds.
  paper            section 1 with pen and paper (made-up speeds only)
  check            sums against closed forms and scans
  pre F; cal F K N (part K of N); sky F C[,C]; lines F      errors, zeros, made-up skies, lines and power
  lens; comp F; light F                                    companions and bent light: ranges of beta (no disc speed)
  dry F C SEED     a made-up sky through the whole reading
  seal; read       sha256 of program, rules and skies; the one reading (refuses without a valid seal)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time, hashlib
sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_k] = "1"
import numpy as np; np.seterr(all="ignore")          # false alarms of this Mac's matmul; results are tested for finite numbers
from scipy.special import iv, kv, erfc, erf
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..")); EXT = os.path.join(ROOT, "_external_data")
UNIT = 3.0856775814913673e13; A0 = dict(canonical=9.36e-11 * UNIT, alt=1.131e-10 * UNIT); FT = ("canonical", "alt")      # (km/s)^2 per kpc
G = 4.30091e-6; LN = math.log(10); D0 = .0741
PLACES = ("NEAR", "R5", "R10", "PUSH"); BG = (.05, .1, .2, .35, .5, .75, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 40); NB = len(BG)
PL = [(None, 0.)] + [(w, b) for w in PLACES for b in BG]; NP = len(PL)
def at(w, b): return 0 if b == 0 else 1 + PLACES.index(w) * NB + BG.index(b)
def pname(i): return "no broken charge" if i == 0 else f"{PL[i][0]} {PL[i][1]:g}"
NAMES = ("edge level", "edge gas", "edge mass", "edge reach", "0.7 level", "0.7 gas", "0.7 mass", "star level", "star gas", "star mass"); RE = 3
SAMP = ("ALL", "SPARC", "Ap+WAL", "old", "new", "M>9.5", "tilt 45-75", "no bulge", "last>=3 Rd")

# ---------- where broken charge lies: let go at rest at s, falls through the middle of a flat-curve well (pull v^2/r) and back.
# speed at r: v sqrt(2 ln(s/r)); with q = sqrt(ln(s/r)) the time spent beyond r is erf(q) of the whole, inside r erfc(q)
_q = (np.arange(4000) + .5) / 4000
_XT = np.concatenate([[0.], np.geomspace(1e-5, 1, 500)])
def _spread(x, fall=True):                                        # equal amounts per length out to 1: share inside x
    if not fall: return np.minimum(x, 1.)
    return np.array([np.mean(np.where(_q <= t, 1., erfc(np.sqrt(np.log(np.maximum(_q / t, 1.)))))) if t > 0 else 0. for t in np.atleast_1d(x)])
_FU = _spread(_XT); _UT = np.concatenate([[0.], np.geomspace(1e-4, 60, 600)]); _s = (np.arange(6000) + .5) * 30 / 6000; _ws = _s * np.exp(-_s); _ws = _ws / _ws.sum()
_FN = np.array([np.sum(_ws * np.where(_s <= t, 1., erfc(np.sqrt(np.log(np.maximum(_s / t, 1.)))))) if t > 0 else 0. for t in _UT])
def inside(w, r, Rd, Rp, fall=True):
    """share of the broken charge inside r (kpc)"""
    if w == "NEAR": u = r / Rd; return np.interp(u, _UT, _FN) if fall else 1 - (1 + u) * np.exp(-u)
    x = r / (5 * Rd if w == "R5" else 10 * Rd if w == "R10" else Rp); return np.interp(np.minimum(x, 1.), _XT, _FU) if fall else np.minimum(x, 1.)
def push_radius(Mb, a0): return np.sqrt(G * Mb / (a0 * D0 ** 2 / (1 - D0)))   # where the calm charge's own pull under the law falls to D0 a0

# ---------- the law ----------
def law2(b, r, a): q = np.sqrt(b * b + 4 * a * r * b); return .5 * (b + q), .5 * (1 + (b + 2 * a * r) / q)      # V^2 and dV^2/db; b = V^2 of stars + gas + broken charge

# ---------- discs (after srt1b) ----------
class T_: pass
def copy(L, **k): M = T_(); M.__dict__.update(L.__dict__); M.__dict__.update(k); return M
def total(ms, mg): return np.log10(10 ** ms + 10 ** mg)
def gas_share(ms, mg): m = total(ms, mg); return mg - ms - np.polyval(np.polyfit(m - 10, mg - ms, 2), m - 10)
def dress(L): L.m = total(L.ms, L.mg); L.x = gas_share(L.ms, L.mg); return L
def load(drop_last=False, images=False):
    d = dict(np.load(os.path.join(EXT, "rgo1_rings.npz"))); fb = np.load(os.path.join(EXT, "dsp1_layout.npz"))["fb"]
    J = np.where((d["inc"] >= 30) & (d["inter"] == 0) & (np.log10(10 ** d["ms"] + 10 ** d["mg"]) >= 9))[0]; assert len(J) == 354
    L = T_(); L.n = len(J); L.name = d["name"][J]; [setattr(L, k, d[k][J].astype(float)) for k in ("ms", "mg", "Rd", "inc", "ei", "eD", "src", "new")]; L.fb = fb[J].copy(); st = d["st"].copy()
    if images: im = np.isfinite(d["sti"]); st[im] = d["sti"][im]; L.Rd = np.where(np.isfinite(d["Rdi"][J]), d["Rdi"][J], L.Rd)
    ins, who, mid, edge = [], [], [], []
    for q, j in enumerate(J):
        h = np.where(d["id"] == j)[0]; h = h[:-1] if drop_last else h; r = d["r"][h]; a = h[(r >= d["Rd"][j]) & (r <= .5 * r[-1])]; ins += list(a); who += [q] * len(a); mid.append(h[:-1][np.argmin(abs(r[:-1] / r[-1] - .7))]); edge.append(h[-1])
    h = np.array(ins + mid + edge); L.ni = len(ins); L.D = np.concatenate([who, np.arange(L.n), np.arange(L.n)]).astype(int); L.ring = h
    L.r, L.st, L.gs, L.shc, L.sha = d["r"][h], np.maximum(st[h], 1.), d["gs"][h], d["shc"][h], d["sha"][h]; L.er = np.minimum(d["eV"][h] / d["V"][h], .5) / LN; L.t = L.r / L.r[-L.n:][L.D]
    c = np.bincount(L.D[:L.ni], minlength=L.n); L.has = c > 0; L.who = np.where(L.has)[0]; L.start = np.concatenate([[0], np.cumsum(c[L.has])[:-1]]); L.pos = np.searchsorted(L.who, L.D[:L.ni])
    L.tilt = np.radians(L.ei) / np.tan(np.radians(np.minimum(L.inc, 89.))) / LN; L.shift = np.zeros(len(h)); return dress(L)
def measured(L): return np.log10(np.load(os.path.join(EXT, "rgo1_rings.npz"))["V"][L.ring])                   # called by read() and, after it, by the attack only
def samples(L): return [np.ones(L.n, bool), L.src == 0, L.src > 0, L.new == 0, L.new == 1, L.m >= 9.5, (L.inc >= 45) & (L.inc <= 75), L.fb == 0, L.r[-L.n:] / L.Rd >= 3]
def reach(L): return np.log10(L.r[-L.n:] / L.Rd)
def clouds(L, a0, pl=PL, fall=True, own=None):
    """V^2 of the broken charge at every ring for every place, listed stars; own = its amount disc by disc over the common one"""
    Rp = push_radius(10 ** L.m, a0)[L.D]; Rd = L.Rd[L.D]; c = G * 10 ** L.ms[L.D] / L.r * (1. if own is None else own[L.D]); F = {w: inside(w, L.r, Rd, Rp, fall) for w in PLACES if any(p[0] == w for p in pl)}
    return np.stack([np.zeros(len(L.r)) if p[1] == 0 else c * p[1] * F[p[0]] for p in pl], 1)

# ---------- each disc weighs its own stars by its inner rings with broken charge counted; then the law forecasts ----------
def weigh(L, lv, a0, pl=PL, fall=True, tied=True):
    """edge miss, 0.7 miss (measured less forecast, dex) and star factor (dex), (discs, places). tied: broken charge goes with the weighed stars; else with the listed ones"""
    ni, n = L.ni, L.n; add = lambda q: np.add.reduceat(q, L.start, 0); y = lv - L.shift; r = L.r[:, None]; K = clouds(L, a0, pl, fall); st = L.st[:, None] + (K if tied else 0.); gs = L.gs[:, None] + (0. if tied else K)
    st, gs = np.broadcast_to(st, K.shape), np.broadcast_to(gs, K.shape); w = (1 / (L.er[:ni] ** 2 + .02 ** 2))[:, None]; share = 1 / (1 / (L.tilt[L.who] ** 2 + .03 ** 2)[:, None] + add(w)); f = np.zeros((len(L.who), len(pl)))
    for it in range(12):
        S = st[:ni] * 10 ** f[L.pos]; V2, dV = law2(np.maximum(S + gs[:ni], 1.), r[:ni], a0); g = .5 * dV / V2 * S; e = y[:ni, None] - .5 * np.log10(V2)
        a1, a2 = add(w * g), add(w * e); s = np.clip((add(w * g * e) - a1 * a2 * share - 16. * f) / (add(w * g * g) - a1 * a1 * share + 16.), -.35, .35); f = f + s      # 16 = 1 / 0.25^2
        if abs(s).max() < 1e-4: break
    F = np.zeros((n, len(pl))); F[L.who] = f; out = []
    for h in (slice(ni + n, None), slice(ni, ni + n)): out.append(y[h, None] - .5 * np.log10(law2(np.maximum(st[h] * 10 ** F + gs[h], 1.), r[h], a0)[0]))
    return out[0], out[1], F
def huber(X, s, Y, k=2.):
    w = 1 / s ** 2; H = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T); B = H @ Y; c = (k * s)[:, None]
    for _ in range(6): m = X @ B; B = H @ (m + np.clip(Y - m, -c, c))
    return B
def ten(L, R, sg, j):
    """ten numbers (10, places) from discs j; sg = sizes of error per disc (edge, 0.7, star)"""
    out = []; ck = reach(L)
    for i in range(3):
        q = j if i < 2 else j[L.has[j]]; s = np.sqrt(sg[i][q] ** 2 + .03 ** 2); w = 1 / s ** 2; w = w / w.sum(); cen = lambda v: v[q] - w @ v[q]; X = np.stack([np.ones(len(q)), cen(L.x), cen(L.m)], 1); out.append(huber(X, s, R[i][q]))
        if i == 0: out.append(huber(np.column_stack([X, cen(ck)]), s, R[i][q])[3:])
    return np.concatenate(out)

# ---------- made-up skies ----------
SH = dict(star=.08, gas=.04, dist=.025, step=.05, tilt=.05, speed=.01, size=.04, puff=1., thin=.10)      # common to all discs, meanings as in SRT1's second program
OWN = dict(star=.15, gas=.08, size=.07, level=.025, warp=.035, ring=.02, broken=.10)                       # each disc its own, dex; broken = its amount for its stars
BRK = dict(NEAR1=("NEAR", 1), NEAR4=("NEAR", 4), R5_2=("R5", 2), R10_4=("R10", 4), PUSH1=("PUSH", 1), PUSH4=("PUSH", 4)); RIV = ("law", "field", "weak", "loss", "haloN", "haloC"); CAUSES = RIV + tuple(BRK); LOSS = .055; WEAK = -.15; RISK = .025
def freeman(u): y = np.minimum(u, 80.) / 2; return 2 * y * y * (iv(0, y) * kv(0, y) - iv(1, y) * kv(1, y)) * np.maximum(u / 80., 1) ** -1
def nfw2(L, lM, lc): rho = 3 * .07 ** 2 / (8 * math.pi * G); R2 = (3 * 10 ** lM / (800 * math.pi * rho)) ** (1 / 3); c = 10 ** lc; mu = lambda y: np.log1p(y) - y / (1 + y); return G * 10 ** lM[L.D] * mu((c / R2)[L.D] * L.r) / mu(c)[L.D] / L.r
def halo_mass(ms): M = np.linspace(9.5, 15.5, 1500); q = 10 ** (M - 11.59); return np.interp(ms, M + np.log10(.0702 / (q ** -1.376 + q ** .608)), M)     # Moster and others 2013
def conc(lM): return .905 - .101 * (lM + math.log10(.7) - 12)                                             # Dutton and Maccio 2014
TUNE = {}
def haloC(L, ft, dM=0., dc=0.):
    core = lambda: np.tanh(L.r / (1.75 * 1.678 * L.Rd)[L.D]); b = np.maximum(L.st + L.gs, 1.)
    if ft not in TUNE:
        from scipy.optimize import least_squares
        e = slice(-L.n, None); goal = .5 * np.log10(law2(b, L.r, A0[ft])[0])[e]
        def f(p): lM = halo_mass(L.ms) + p[0] + p[1] * (L.m - 10); return .5 * np.log10(b + nfw2(L, lM, conc(lM)) * core())[e] - goal
        TUNE[ft] = least_squares(f, [0., 0.], loss="soft_l1", f_scale=.05).x
    p = TUNE[ft]; lM = halo_mass(L.ms) + p[0] + p[1] * (L.m - 10) + dM; return b + nfw2(L, lM, conc(lM) + dc) * core()
def truth(L, cause, ft, rng=None, P=None, c=None):
    """true log speeds; P = (place, beta); c = loss by gas share on top"""
    b = np.maximum(L.st + L.gs, 1.); a = A0[ft]; g = (lambda s: rng.normal(0, s, L.n)) if rng is not None else (lambda s: np.zeros(L.n)); P = BRK.get(cause, P)
    if P is not None and P[1] > 0: v = .5 * np.log10(law2(b + clouds(L, a, [P], own=10 ** g(OWN["broken"]))[:, 0], L.r, a)[0])
    elif cause == "haloN": lM = halo_mass(L.ms) + g(.15); v = .5 * np.log10(b + nfw2(L, lM, conc(lM) + g(.11)))
    elif cause == "haloC": v = .5 * np.log10(haloC(L, ft, g(.15), g(.11)))
    else: v = .5 * np.log10(law2(b, L.r, a * 10 ** (WEAK if cause == "weak" else 0.))[0])
    if cause == "field": v = v + (L.shc if ft == "canonical" else L.sha)
    if cause == "loss" or c: v = v - (LOSS if c is None else c) * L.x[L.D] * L.t ** 2
    return v
def observe(L, lv, rng=None, s=None):
    """listed tables and speeds as a true sky would give them; s = common errors"""
    z = dict.fromkeys(SH, 0.); z.update(s or {}); g = (lambda k: rng.normal(0, 1, k)) if rng is not None else np.zeros; n, D = L.n, L.D; big = np.log10(L.Rd); big = big - np.polyval(np.polyfit(L.m, big, 1), L.m)
    es = OWN["star"] * g(n) + z["star"] + z["step"] * L.x + z["tilt"] * (L.m - 10) + z["thin"] * big; eg = OWN["gas"] * g(n) + z["gas"]; ed = L.eD / LN * g(n) + z["dist"]; ez = OWN["size"] * g(n) + z["size"]; u = L.r / L.Rd[D]; fb = L.fb[D]
    O = copy(L, r=L.r * 10 ** ed[D], Rd=L.Rd * 10 ** (ed + ez), ms=L.ms + 2 * ed + es, mg=L.mg + 2 * ed + eg, gs=L.gs * 10 ** (ed + eg)[D], st=L.st * 10 ** (ed + es)[D] * (fb + (1 - fb) * freeman(u * 10 ** -ez[D]) * 10 ** -ez[D] / freeman(u)))
    i2 = np.radians(np.clip(L.inc + L.ei * g(n), 15, 165)); lev = np.log10(np.sin(np.radians(L.inc)) / np.sin(i2)) + OWN["level"] * g(n) + z["speed"]; lv = .5 * np.log10(np.maximum(10 ** (2 * lv) - z["puff"] * 81. * 3.3 * L.t, .5 * 10 ** (2 * lv)))
    return dress(O), lv + lev[D] + OWN["warp"] * g(n)[D] * L.t ** 2 + np.sqrt(L.er ** 2 + (OWN["ring"] if rng is not None else 0.) ** 2) * g(len(lv))
def shared(rng): return {k: rng.normal(0, v) for k, v in SH.items()}
def rngs(ft, kind, i): return [np.random.default_rng([12252026, 7, FT.index(ft), kind, i, k]) for k in range(3)]
F_ = lambda what, ft, c="": os.path.join(EXT, f"exs1b_{what}_{ft}{'_' + str(c) if c != '' else ''}.npz")
def pre(ft, N=200):
    L = load(); R = [[], [], []]; lv = truth(L, "law", ft)
    for i in range(N): O, v = observe(L, lv, rngs(ft, 1, i)[1]); [R[q].append(y[:, 0]) for q, y in enumerate(weigh(O, v, A0[ft], PL[:1]))]
    sg = np.array([.5 * np.subtract(*np.percentile(np.array(r), (84.13, 15.87), axis=0)) for r in R]); np.savez(F_("pre", ft), sg=sg); print(ft, "error per disc, 16/50/84 per cent, dex: edge, 0.7 ring, star factor", [np.round(np.percentile(s[L.has], (16, 50, 84)), 3).tolist() for s in sg])
NCAL, NTAU = 300, 60
def cal(ft, k, nk):
    """at every place: skies with that place and beta true (same dice), read there; also with a loss by gas share on top; and the law with no common errors"""
    L = load(); sg = np.load(F_("pre", ft))["sg"]; J = [np.where(m)[0] for m in samples(L)]; I = np.arange(k, NCAL, nk); Z = np.zeros((len(I), len(J), 10, NP), np.float32); W = np.full_like(Z, np.nan); Q = np.zeros((len(I), len(J), 10), np.float32); t = time.time()
    for h, i in enumerate(I):
        s = shared(rngs(ft, 2, i)[2])
        for p in range(NP):
            for c in ((0., LOSS) if i < NTAU else (0.,)):
                a, b, _ = rngs(ft, 2, i); O, v = observe(L, truth(L, "law", ft, a, P=PL[p], c=c), b, s); R = weigh(O, v, A0[ft], PL[p:p + 1]); n = np.array([ten(O, R, sg, j)[:, 0] for j in J])
                if c: W[h, :, :, p] = (n - Z[h, :, :, p]) / LOSS
                else: Z[h, :, :, p] = n
        O, v = observe(L, truth(L, "law", ft), rngs(ft, 2, i)[1]); R = weigh(O, v, A0[ft], PL[:1]); Q[h] = [ten(O, R, sg, j)[:, 0] for j in J]
        if h == 1: print(ft, k, "s per sky", round((time.time() - t) / 2, 2), flush=True)
    assert np.isfinite(Z).all(); np.savez(F_("cal", ft, k), Z=Z, W=W[I < NTAU], Q=Q, nk=nk)
def getcal(ft): nk = int(np.load(F_("cal", ft, 0))["nk"]); c = [np.load(F_("cal", ft, k)) for k in range(nk)]; return {q: np.concatenate([x[q] for x in c]) for q in ("Z", "W", "Q")}
def sky(ft, cause, N=200):
    L = load(); sg = np.load(F_("pre", ft))["sg"]; J = [np.where(m)[0] for m in samples(L)]; out = np.zeros((N, len(J), 10, NP), np.float32); t = time.time()
    for i in range(N): a, b, c = rngs(ft, 10 + CAUSES.index(cause), i); O, v = observe(L, truth(L, cause, ft, a), b, shared(c)); R = weigh(O, v, A0[ft]); out[i] = [ten(O, R, sg, j) for j in J]
    assert np.isfinite(out).all(); np.savez(F_("sky", ft, cause), n=out); print(ft, cause, N, "skies", round((time.time() - t) / N, 2), "s each", flush=True)

# ---------- misfit, words, lines ----------
ALL10 = np.arange(10)
def ruler(C, q, extra=None, use=ALL10):
    Z = C["Z"][:, q].astype(float); N = len(Z); z = Z.mean(0); cov = np.array([np.cov(Z[:, :, p].T) for p in range(NP)]) + (0. if extra is None else extra)
    W = np.array([np.linalg.cholesky(np.linalg.inv(c[np.ix_(use, use)]) * (N - len(use) - 2) / (N - 1)).T for c in cov]); return dict(z=z, cov=cov, sd=np.sqrt(np.array([np.diag(c) for c in cov])).T, W=W, tau=C["W"][:, q].astype(float).mean(0), use=use)
def judge(n, K):
    """n (10, places). C best over places and beta (beta 0 left out of C: it is 'none'); G = law with a loss by gas share of free size; H = both at each place"""
    u = K["use"]; d = n - K["z"]; e = np.einsum("pab,bp->pa", K["W"], d[u]); t = np.einsum("pab,bp->pa", K["W"], K["tau"][u]); C = (e ** 2).sum(1); c = (e * t).sum(1) / (t ** 2).sum(1); H = C - c * c * (t ** 2).sum(1); im = 1 + int(np.argmin(C[1:]))
    return dict(C=float(C[im]), at=im, G=float(H[0]), loss=float(c[0]), none=float(C[0]), trend=float(d[1, 0] / K["sd"][1, 0]), curve=C, H=H, d=d)
def word(o, hi, lo, trend=True):
    if trend and o["trend"] > -2: return "NO TREND"
    if o["C"] > hi and o["C"] > o["G"]: return "DO NOT"
    if o["C"] < lo and o["C"] < o["G"] and o["none"] - o["C"] >= 9: return "DO IT"
    return "CANNOT TELL"
def set_lines(J):
    """hi: every true broken charge leaves at most 2.5 per cent of its skies above it, the least favourable counts; lo: the largest value, not above hi, at which no rival is told DO IT in more than 2.5 per cent. Trend rule set aside for both"""
    hi = lo = max(np.percentile([o["C"] for o in J[c]], 100 * (1 - RISK)) for c in BRK)
    for c in RIV:
        v = sorted(o["C"] for o in J[c] if o["C"] < o["G"] and o["none"] - o["C"] >= 9); k = int(RISK * len(J[c]))
        if len(v) > k: lo = min(lo, v[k])
    return float(hi), float(lo)
WORDS = ("DO IT", "DO NOT", "CANNOT TELL", "NO TREND")
def skies(ft): return {c: np.load(F_("sky", ft, c))["n"] for c in CAUSES}
def lines(C, S, q, extra=None, use=ALL10, seed=0):
    K = ruler(C, q, extra, use); rng = np.random.default_rng([78, q, seed]); root = 0.
    if extra is not None: w, U = np.linalg.eigh(extra); root = U * np.sqrt(np.maximum(w, 0))
    J = {c: [judge(n + (0. if extra is None else (root @ rng.normal(size=10))[:, None]), K) for n in S[c][:, q].astype(float)] for c in CAUSES}; hi, lo = set_lines(J)
    pw = lambda tr: {c: {w: round(float(np.mean([word(o, hi, lo, tr) == w for o in J[c]])), 3) for w in WORDS} for c in CAUSES}
    return K, dict(hi=hi, lo=lo, power=pw(False), power_trend=pw(True), med={c: [round(float(np.median([o[k] for o in J[c]])), 1) for k in ("C", "G", "none")] for c in CAUSES}), J
def show_lines(ln, P=print):
    P(f"  DO NOT if C > {ln['hi']:.1f} and C > G; DO IT if C < {ln['lo']:.1f}, C < G and none - C >= 9")
    for c in CAUSES: P(f"    true {c:<6} middle C {ln['med'][c][0]:6.1f}  G {ln['med'][c][1]:6.1f}  none {ln['med'][c][2]:6.1f} | " + "  ".join(f"{w} {100 * ln['power'][c][w]:5.1f} %" for w in WORDS[:3]) + f" | with the trend rule: NO TREND {100 * ln['power_trend'][c]['NO TREND']:5.1f} %")
def row(v, f="{:11.4f}"): return "".join(f.format(x) for x in v)
def report(ft):
    C = getcal(ft); S = skies(ft)
    for q, tag in enumerate(SAMP):
        K, ln, J = lines(C, S, q); print(f"\n== {ft}, {tag} ==")
        if q == 0:
            print("  number              " + "".join(f"{n:>11}" for n in NAMES)); print("  zero, none          " + row(K["z"][:, 0])); print("  error, none         " + row(K["sd"][:, 0])); print("  of it own errors    " + row(C["Q"][:, 0].std(0))); print("  loss of 0.055 does  " + row(K["tau"][:, 0] * .055)); print("  middle of the skies read by the law alone, less zero, dex")
            for c in CAUSES: print(f"    true {c:<6}       " + row(np.median(S[c][:, 0, :, 0], 0) - K["z"][:, 0]))
            print("  place and beta found, 16/50/84 of beta; share of skies with the right place:", {c: (np.percentile([PL[o["at"]][1] for o in J[c]], (16, 50, 84), method="nearest").tolist(), round(float(np.mean([PL[o["at"]][0] == BRK[c][0] for o in J[c]])), 2)) for c in BRK})
        show_lines(ln)

# ---------- section 1 with pen and paper ----------
def paper():
    P = print; MS = 1.989e33; PC = 3.0857e18; mp = 1.6726e-24; kB = 1.3807e-16; E = 1e51; v = 9e7; L = load(); e = slice(-L.n, None)
    m84 = 4 * math.pi / 3 * 4 / 25 * 1.152 ** 5 * E / v ** 2; P(f"(i) blast wave without losses (R = 1.152 (E t^2/rho)^(1/5)): M v^2 = (4 pi/3)(4/25) 1.152^5 E, so {m84 / MS:.0f} Msun of gas when the FRONT goes 900 km/s, whatever the density; the gas behind it goes 675 then. If the GAS must go 900: {m84 / MS * .5625:.0f} Msun")
    x = np.geomspace(.1, 100, 20001); x = .5 * (x[1:] + x[:-1]); dx = np.diff(np.geomspace(.1, 100, 20001)); lm = np.log10(x); ph = np.where(x < 1, .158 * np.exp(-(lm - math.log10(.079)) ** 2 / 2 / .69 ** 2), .158 * np.exp(-math.log10(.079) ** 2 / 2 / .69 ** 2) * x ** -1.3) / x; nsn = (ph * dx)[(x >= 8)].sum() / (x * ph * dx).sum()
    live = nsn / .58 + .0013 / .58; P(f"    explosions: {nsn:.4f} per Msun of stars ever made (Chabrier, 8 to 100 Msun) and 0.0013 of the other kind; 0.58 of the mass still lives: {live:.4f} per living Msun; gas run over: {live * m84 / MS:.2f} times the living stars")
    for ft in FT:
        a = A0[ft]; b = np.maximum(L.st + L.gs, 1.); u = np.linspace(.25, 6, 24); Rg = 2 * L.Rd; res = []; dsk = []
        for i in range(L.n):
            r = u * L.Rd[i]; bs = G * 10 ** L.ms[i] / L.Rd[i] * freeman(u); bg = G * 10 ** L.mg[i] / Rg[i] * freeman(r / Rg[i]); bb = bs + bg; c = (law2(bb, r, a)[0] - bb) * r / G      # calm charge inside r, round
            rc = np.gradient(c, r) / (4 * math.pi * r * r); sc = np.gradient(c, r) / (2 * math.pi * r); sg_ = 10 ** L.mg[i] / (2 * math.pi * Rg[i] ** 2) * np.exp(-r / Rg[i]); w = u * np.exp(-u); w = w / w.sum(); res.append(live * m84 / MS * (w * rc / (sg_ / .3)).sum()); dsk.append(live * m84 / MS * (w * sc / sg_).sum())       # gas layer 0.3 kpc thick
        P(f"    {ft}: beta = gas run over x (charge over gas where the stars are). Round halo, gas layer 0.3 kpc thick: middle of 354 discs {np.median(res):.2f} (16 to 84 per cent {np.percentile(res, 16):.2f} to {np.percentile(res, 84):.2f}); all charge pressed into the gas layer: {np.median(dsk):.1f} ({np.percentile(dsk, 16):.1f} to {np.percentile(dsk, 84):.1f})")
    rho = 1.4 * mp; R = (3 * m84 / (4 * math.pi * rho)) ** (1 / 3); col = rho * R / 3; P(f"(ii) one atom per cm^3: the shell is {R / PC:.1f} pc wide and {col:.1e} g/cm^2 thick; a charge is met about once if the touch is {1 / col:.1e} cm^2/g (thinner gas needs more, as density^(-2/3))")
    T = mp * v * v / 3 / kB; z = T / 2.725; rb = .0224 * 1.878e-29 * z ** 3 * .75; H = 2.27e-18 * math.sqrt(9.0e-5) * z * z; P(f"    protons fly at 900 km/s (root mean square) at {T:.2e} K, 1 + z = {z:.1e}; free protons {rb:.1e} g/cm^3, expansion {H:.1e} per s; meetings within the age of that time: {rb * 5e4 * v / (2 * H):.1e}; harmless below one meeting in all: {5e4 / (rb * 5e4 * v / (2 * H)):.0e} cm^2/g; a blast then breaks {5e4 / (rb * 5e4 * v / (2 * H)) * col:.0e} of what it runs over")
    P("(iii) let go at rest at s in a flat-curve well: speed v sqrt(2 ln(s/r)); share of the time inside r = erfc(sqrt(ln(s/r))); share inside r of the cloud")
    rr = np.array([.1, .2, .3, .5, .7, .9]); s = 1.; q = [];
    for x_ in rr:                                               # own orbit by small steps against the closed form
        t = np.linspace(0, 1, 200001)[1:-1]; y = 1 - t ** 2; dt = 2 * t / np.sqrt(2 * np.log(1 / y)); q.append((dt * (y < x_)).sum() / dt.sum())
    P("    orbit by small steps:", np.round(q, 4), " closed form:", np.round(erfc(np.sqrt(np.log(1 / rr))), 4)); uu = np.array([.5, 1, 1.678, 2.2, 3, 5, 7, 10]); P("    radius in disc lengths  ", uu)
    for w in PLACES[:3]: P(f"    {w:<5} fallen", np.round(inside(w, uu, 1., 0.), 3), " where broken", np.round(inside(w, uu, 1., 0., False), 3))
    for ft in FT: Rp = push_radius(10 ** L.m, A0[ft]); P(f"    PUSH, {ft}: radius {np.percentile(Rp, 16):.0f} / {np.median(Rp):.0f} / {np.percentile(Rp, 84):.0f} kpc (1e11 Msun: {push_radius(1e11, A0[ft]):.0f}); share inside the last ring, middle disc", round(float(np.median(inside("PUSH", L.r[e], L.Rd, Rp))), 3), " where broken", round(float(np.median(L.r[e] / Rp)), 3))
    J = np.arange(L.n); sg = np.full((3, L.n), .06); P("(iv) noise-free made-up speeds, law + broken charge true, read by the law alone: slope of the miss on gas share (dex per factor ten)")
    for ft in FT:
        a = A0[ft]; P(f"  {ft}: edge, stars weighed inside | edge, 0.7 ring, inner rings, stars as listed | stars' own factor: slope")
        for w in PLACES:
            best = 0.
            for b in BG:
                lv = truth(L, "law", ft, P=(w, b)); R = weigh(L, lv, a, PL[:1]); n = ten(L, R, sg, J)[:, 0]; m = lv - .5 * np.log10(law2(np.maximum(L.st + L.gs, 1.), L.r, a)[0]); X = np.stack([np.ones(L.n), L.x - L.x.mean(), L.m - L.m.mean()], 1); ls = lambda y, k=slice(None): np.linalg.lstsq(X[k], y[k], rcond=None)[0][1]; inn = np.full(L.n, np.nan); inn[L.who] = np.add.reduceat(m[:L.ni], L.start) / np.bincount(L.D[:L.ni], minlength=L.n)[L.who]; best = min(best, n[1])
                if b in (.2, .5, 1, 2, 4, 8, 40): P(f"    {w:<5} beta {b:<4g} {n[1]:+.4f} | {ls(m[e]):+.4f} {ls(m[L.ni:L.ni + L.n]):+.4f} {ls(inn, L.has):+.4f} | {n[8]:+.3f} (level {n[7]:+.2f}, edge level {n[0]:+.3f})")
            P(f"    {w}: most negative edge slope at any beta {best:+.4f}")
def check():
    L = load(); P = print
    for ft in FT:
        a = A0[ft]; big = max(max(abs(x).max() for x in weigh(L, truth(L, "law", ft, P=PL[p]), a, PL[p:p + 1])) for p in range(NP)); P(ft, "every place true, no errors, read there: largest miss", f"{big:.1e}")
        rng = np.random.default_rng(5); O, v = observe(L, truth(L, "R5_2", ft, rng), rng, shared(rng)); f = weigh(O, v, a)[2]; fs = np.arange(-1.6, 1.4001, .001); worst = 0.; ps = (0, at("NEAR", 4), at("R5", 40), at("PUSH", 2)); K = clouds(O, a)
        for d in rng.choice(L.who, 40, replace=False):
            h = np.where(O.D[:O.ni] == d)[0]; w = 1 / (O.er[h] ** 2 + .02 ** 2)
            for p in ps: e_ = v[h, None] - .5 * np.log10(law2(np.maximum((O.st[h, None] + K[h, p][:, None]) * 10 ** fs + O.gs[h, None], 1.), O.r[h, None], a)[0]); M = (w[:, None] * e_ ** 2).sum(0) - (w[:, None] * e_).sum(0) ** 2 / (1 / (O.tilt[d] ** 2 + .03 ** 2) + w.sum()) + 16 * fs ** 2; worst = max(worst, float(np.interp(f[d, p], fs, M) - M.min()))
        P("  star factor against a plain scan, 40 discs, four places: worst sum of squares above the lowest", f"{worst:.1e}")
    t = _spread(np.array([.2]))[0]; P("share inside a fifth, even cloud:", round(float(t), 4), "by a random draw", round(float(np.mean(np.random.default_rng(1).random(400000) < np.where((q := np.random.default_rng(2).random(400000)) <= .2, 1, erfc(np.sqrt(np.log(np.maximum(q / .2, 1))))))), 4))
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "CIG1_light_a0_by_colour", "blind_second_program")); import b_model as B; a = A0["canonical"]
    for M in (1e10, 1e11, 1e12): P(f"light of a point of {M:.0e}: mine over CIG1's blind module, seven rings", np.round(rings(M, a) / B.ring_excess(np.array([M]), np.array([0.]), np.array([9.36e-11 * B.A0U]), 1000.)[0], 4))

# ---------- companions ----------
def size_line(): L = load(); X = np.stack([np.ones(L.n), L.ms - 10, L.mg - 10], 1); c = np.linalg.lstsq(X, np.log10(L.Rd), rcond=None)[0]; return c, float(np.std(np.log10(L.Rd) - X @ c))
CB = (0.,) + BG
def comp(ft):
    """slope of companion speed on gas share, law + broken charge, at CGS1B's own companions, true star masses behind listed ones as there"""
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "CGS1B_blind_companions")); import cgs1b_lib as Q; from scipy.ndimage import gaussian_filter
    h, c = Q.hosts(); p, _ = Q.hosts(lo=7.5, hi=12.5); st = .02; es, eg = np.arange(6.5, 12.6, st), np.arange(7.5, 11.6, st); l = np.log(gaussian_filter(np.histogram2d(p["msS"], p["lgas"], [es, eg])[0], .10 / st) + 1e-6)
    i = np.clip(((h["msS"] - es[0]) / st).astype(int), 5, len(es) - 7); j = np.clip(((h["lgas"] - eg[0]) / st).astype(int), 0, len(eg) - 2); A, M, C_ = (l[np.clip(i + o, 0, len(es) - 2), j] for o in (-5, 0, 5)); E = .12; mean = E ** 2 * np.clip((C_ - A) / .2, -12, 12); sd = np.sqrt(np.clip(E ** 2 + E ** 4 * np.clip((C_ + A - 2 * M) / .01, -40, 20), (.3 * E) ** 2, (1.4 * E) ** 2))
    sc, _ = size_line(); a0 = A0[ft]; lb = np.arange(8.4, 12.21, .15); fs = np.arange(-3., .001, .2); LBg, FSg = np.meshgrid(lb, fs, indexing="ij"); Mb = 10 ** LBg.ravel(); Ms = Mb * 10 ** FSg.ravel(); Mg = np.maximum(Mb - Ms, 1e-3 * Mb); Rd = 10 ** (sc[0] + sc[1] * (np.log10(Ms) - 10) + sc[2] * (np.log10(Mg) - 10)); Rp = push_radius(Mb, a0); r = Q.RG
    ih = c["h"]; ms, lg = h["msS"][ih], h["lgas"][ih]; x, w = np.polynomial.hermite_e.hermegauss(7); w = w / w.sum(); lr = np.log(Q.RP); y = np.clip((np.log(c["R"]) - lr[0]) / (lr[1] - lr[0]), 0, len(lr) - 1.0001); J = y.astype(int); ey = y - J; out = {}
    def slope(T):
        o = 0.
        for x_, w_ in zip(x, w):
            m = ms + mean[ih] + sd[ih] * x_; b = np.log10(10 ** m + 10 ** lg); u = np.clip((b - lb[0]) / .15, 0, len(lb) - 1.0001); v = np.clip((m - b - fs[0]) / .2, 0, len(fs) - 1.0001); a_, b_ = u.astype(int), v.astype(int); du, dv = u - a_, v - b_
            s = sum(p1 * p2 * p3 * T[a_ + d1, b_ + d2, J + d3] for d1, p1 in ((0, 1 - du), (1, du)) for d2, p2 in ((0, 1 - dv), (1, dv)) for d3, p3 in ((0, 1 - ey), (1, ey))); o = o + w_ * 10 ** (2 * s)
        return Q.inner(h, ih, c["R"], .5 * np.log10(o))
    for pl in PLACES:
        F = np.stack([inside(pl, r, Rd[k], Rp[k]) for k in range(len(Mb))]); o = []
        for b in CB: Me = Mb[:, None] + b * Ms[:, None] * F; g = law2(G * Me / r, r, a0)[0] / r; T = np.log10(Q.los(g)).reshape(len(lb), len(fs), -1); o.append(slope(T))
        out[pl] = o; print(ft, pl, "slope of companions' speed on gas share, true:", {b: round(v, 4) for b, v in zip(CB, o)}, flush=True)
    json.dump(out, open(F_("comp", ft).replace(".npz", ".json"), "w"))
def want(ft, row_=None, page=False):
    """beta whose slope, read as CGS1B reads it (0.78 x true; page: 0.91 x true + 0.012), lies within 2 errors"""
    D = os.path.join(ROOT, "closure_2026_12_24", "CGS1B_blind_companions"); T = json.load(open(F_("comp", ft).replace(".npz", ".json"))); m = json.load(open(os.path.join(D, f"cgs1b_main_{ft}.json"))); b, e, off = m["cmp"], m["err"], 0.
    if row_: b, e, off = row_["cmp"], row_["err"], row_["true"]["law"] - m["true"]["law"]
    if page: b, e = -.059, .017
    rd = (lambda t: .91 * t + .012) if page else (lambda t: .78 * t); return {w: rng_of(lambda s: ((rd(s + off) - b) / e) ** 2, CB, T[w], 4., False) for w in PLACES}
def comp_rows(ft):
    D = os.path.join(ROOT, "closure_2026_12_24", "CGS1B_blind_companions"); o = {}
    for k in (0, 1): o.update({a: b for a, b in json.load(open(os.path.join(D, f"cgs1b_rows_{ft}_{k}of2.json"))).items() if b["kind"] == "counted"})
    return o
FINE = np.concatenate([[0.], np.geomspace(.01, 40, 1200)])
def rng_of(f, bs, vals, line, above_best=True):
    """[lowest, highest] beta with f(value) under line (above its own best); value drawn smoothly through the grid; None if there is none; 40 = end of the grid"""
    g = lambda b: np.arcsinh(np.asarray(b, float) / .1); y = f(PchipInterpolator(g(bs), vals)(g(FINE))); ok = y <= line + (y.min() if above_best else 0.); return [float(FINE[ok][0]), float(FINE[ok][-1])] if ok.any() else None

# ---------- bent light ----------
RE_ = None
def edges():
    global RE_
    if RE_ is None:
        sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "CIG1_light_a0_by_colour", "blind_second_program")); import b_model as B; RE_ = (B.RN.copy(), B._rw.copy())
    return RE_
def rings(Mp, a0, Mc=0., F=None, rcut=1000.):
    """bent light (excess surface density, Msun/pc^2) per ring of a point Mp and a cloud Mc F(r) under the law; extra pull cut at rcut"""
    RN, rw = edges(); r = np.geomspace(1., rcut, 3000); Me = Mp + (Mc * F(r) if Mc else 0. * r); D = law2(G * Me / r, r, a0)[0] * r / G; D = np.maximum.accumulate(D); dM = np.diff(D); rm = np.sqrt(r[1:] * r[:-1]); lr = np.log(r); out = np.zeros(RN.shape)
    for q, R in np.ndenumerate(RN):
        far = rm > R; s = np.where(far, 1 - np.sqrt(np.maximum(1 - (R / rm) ** 2, 0)), 1.); cyl = D[0] + (dM * s).sum(); rho = lambda x: np.interp(np.log(x), .5 * (lr[1:] + lr[:-1]), dM / (np.diff(lr) * 4 * math.pi * rm ** 3)) * (x < rcut)
        u = (np.arange(400) + .5) / 400 * math.acosh(rcut / R); sig = 2 * (rho(R * np.cosh(u)) * R * np.cosh(u)).sum() * math.acosh(rcut / R) / 400; out[q] = (cyl / (math.pi * R * R) - sig) / 1e6
    return (out * rw / 2).sum(-1)
def lens():
    """ten lenses in place of all of one colour (ten equal parts by weight in weighed star mass), and the half-light radius that goes with a weighed mass among MaNGA's galaxies"""
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "CIG2_light_on_weighed_stars", "blind_second_program")); import c_weigh as W; cat, new, S, sk = W.load(); J = json.load(open(os.path.join(ROOT, "closure_2026_12_24", "CIG2_light_on_weighed_stars", "blind_second_program", "c_run_final.json"))); o = {}
    for ft in FT:
        for col, red in W.COL.items():
            cf = np.array(J[ft]["main"][col]["coef"]); q = [np.flatnonzero(s.ok & (s.red == red)) for s in sk]; lw = np.concatenate([cf[0] + cf[1] * (s.lm[k] - 11) + cf[2] * (s.new[k] - 11) for s, k in zip(sk, q)]); nw = np.concatenate([s.new[k] for s, k in zip(sk, q)]); w = np.concatenate([s.W[k].sum(1) for s, k in zip(sk, q)])
            gas = (W.L.hot_gas if red else W.L.cold_gas)(10 ** nw); i = np.argsort(lw); c = np.cumsum(w[i]) / w.sum(); part = np.minimum((c * 10).astype(int), 9); av = lambda v: np.array([np.average(v[i][part == p], weights=w[i][part == p]) for p in range(10)]); k = np.flatnonzero(S.red == red); y = W.weigh(S, k, W.FOOT[ft]); g = np.isfinite(y); P = np.polyfit(y[g] - 11, np.log10(S.r[4][k][g]), 1)
            o[f"{ft} {col}"] = dict(lw=av(lw).tolist(), lgas=np.log10(av(gas)).tolist(), size=P.tolist(), rmid=float(np.median(S.r[4][k][g])), n=len(lw)); print(ft, col, len(lw), "lenses; weighed log star mass in ten parts", np.round(o[f"{ft} {col}"]["lw"], 2), "log gas", np.round(o[f"{ft} {col}"]["lgas"], 2), "half-light radius at 1e11", round(10 ** P[1], 2), "kpc")
    json.dump(o, open(F_("lens", "both").replace(".npz", ".json"), "w"))
def printed(ft):
    """light, A x law and errors per ring as c_run_final.out prints them (the main reading)"""
    t = open(os.path.join(ROOT, "closure_2026_12_24", "CIG2_light_on_weighed_stars", "blind_second_program", "c_run_final.out")).read(); t = t[t.index(f"==== {ft}"):]; o = {}
    for col in ("blue", "red"):
        s = t[t.index(f"{col}: shape"):].split("\n")[1:4]; o[col] = [np.array([float(x) for x in l.replace("A x law", "").replace("light", "").replace("+-", "").replace("KiDS", "").replace("DECADE", "").split()]) for l in s]; assert all(len(v) == 14 for v in o[col])
    return o
LB_ = (0., .05, .1, .2, .35, .5, .75, 1, 1.5, 2, 4, 8, 20, 40)
def light(ft):
    """log of the change of 'light over law' when broken charge is counted: more weight outside, but the weighed stars lose what lies inside the half-light sphere: M' = M / (1 + 2 beta F(half))"""
    O = json.load(open(F_("lens", "both").replace(".npz", ".json"))); Y = printed(ft); a = A0[ft]; out = {}
    for w in PLACES:
        out[w] = {}
        for col in ("blue", "red"):
            q = O[f"{ft} {col}"]; T = []
            for b in LB_:
                t = 0.
                for lw, lg in zip(q["lw"], q["lgas"]):
                    rh = 10 ** np.polyval(q["size"], lw - 11); Rd = rh / 1.678; Rp = float(push_radius(10 ** lw + 10 ** lg, a)); Ms = 10 ** lw / (1 + 2 * b * float(inside(w, rh, Rd, Rp))); t = t + rings(Ms + 10 ** lg, a, b * Ms, (lambda r: inside(w, r, Rd, Rp)) if b else None)
                T.append(t / 10)
            T = np.array(T); y, al, e = Y[col]; T0 = al * np.tile(T / T[0], (1, 2)); A = (y * T0 / e ** 2).sum(1) / (T0 ** 2 / e ** 2).sum(1); sh = np.log10(A / A[0]); chi = [float((((y - A_ * t_) / e) ** 2).sum()) for A_, t_ in zip(A, T0)]
            out[w][col] = dict(shift=sh.tolist(), chi=chi); print(ft, w, col, "change of log(light over law):", {b: round(float(v), 3) for b, v in zip(LB_, sh)}, "ring misfit", np.round(chi, 1).tolist(), flush=True)
    json.dump(out, open(F_("light", ft).replace(".npz", ".json"), "w"))
def light_rows(ft): d = json.load(open(os.path.join(ROOT, "closure_2026_12_24", "CIG2_light_on_weighed_stars", "blind_second_program", "c_run_final.json")))[ft]; return d["main"], d["rows"]
def lightfit(m, B, R):
    """misfit of blue and red log light over law, errors linked as the error of their difference says"""
    sb, sr = m["blue"]["s"], m["red"]["s"]; c = .5 * (sb ** 2 + sr ** 2 - m["D"]["s"] ** 2); c = np.clip(c, 0, .95 * sb * sr); V = np.linalg.inv(np.array([[sb * sb, c], [c, sr * sr]])); x = np.stack([m["blue"]["la"] + B, m["red"]["la"] + R]); return np.einsum("i...,ij,j...->...", x, V, x)
def allow(ft, m=None):
    S = json.load(open(F_("light", ft).replace(".npz", ".json"))); m = m or light_rows(ft)[0]; g = lambda b: np.arcsinh(np.asarray(b, float) / .1); o = {}
    for w in PLACES: B, R = (PchipInterpolator(g(LB_), S[w][c]["shift"])(g(FINE)) for c in ("blue", "red")); y = lightfit(m, B, R); ok = y <= y.min() + 4; o[w] = [float(FINE[ok][0]), float(FINE[ok][-1])] + [float(y.min()), float(FINE[np.argmin(y)])]
    return o
def fromdiscs(H): return {w: rng_of(lambda y: y, (0.,) + BG, np.concatenate([[H[0]], H[at(w, BG[0]):at(w, BG[-1]) + 1]]), 3.84) for w in PLACES}
def joint(w, c, l, d):
    if c[w] is None: return None
    lo, hi = max(c[w][0], l[w][0], d[w][0]), min(c[w][1], l[w][1], d[w][1]); return [lo, hi] if lo <= hi else None
def serve(c, l, d): o = {w: joint(w, c, l, d) for w in PLACES}; return [w for w in PLACES if o[w]], o
fmt = lambda r: "none" if r is None else f"{r[0]:.2f} to {'40+' if r[1] >= 39.9 else format(r[1], '.2f')}"

# ---------- the reading ----------
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
def files(): j = lambda w, f: F_(w, f).replace(".npz", ".json"); return [j("lens", "both")] + [x for f in FT for x in [F_("pre", f), j("comp", f), j("light", f)] + [F_("cal", f, k) for k in range(int(np.load(F_("cal", f, 0))["nk"]))] + [F_("sky", f, c) for c in CAUSES]]
def seal(): p = os.path.join(HERE, "SEAL.json"); assert not os.path.exists(p), "sealed already"; json.dump(dict(time=time.strftime("%Y-%m-%d %H:%M:%S %Z"), **{k: sha(os.path.join(HERE, k)) for k in ("exs1b.py", "RULES_B.md")}, stores={os.path.basename(f): sha(f) for f in files()}), open(p, "w"), indent=1); print("sealed")
def sealed(): q = json.load(open(os.path.join(HERE, "SEAL.json"))); assert all(q[k] == sha(os.path.join(HERE, k)) for k in ("exs1b.py", "RULES_B.md")) and all(q["stores"][os.path.basename(f)] == sha(f) for f in files()), "seal broken"; return q["time"]
def scatter(L, R, sg, j, rng, N=400): return np.cov(np.array([ten(L, R, sg, rng.choice(j, len(j)))[:, 0] for _ in range(N)]).T)
def changed(ft, L):
    s = 10 ** .15; a = A0[ft]; k = {}
    return {"full field equation": (copy(L, shift=L.shc if ft == "canonical" else L.sha), a, k), "last ring out": (load(drop_last=True), a, k), "stars 0.15 heavier": (dress(copy(L, ms=L.ms + .15, st=L.st * s)), a, k), "stars 0.15 lighter": (dress(copy(L, ms=L.ms - .15, st=L.st / s)), a, k), "gas 0.15 heavier": (dress(copy(L, mg=L.mg + .15, gs=L.gs * s)), a, k), "star discs from images": (load(images=True), a, k), "a0 0.1 higher": (L, a * 10 ** .1, k), "a0 0.1 lower": (L, a / 10 ** .1, k),
            "broken, does not fall": (L, a, dict(fall=False)), "with listed star mass": (L, a, dict(tied=False))}
def widen(C, q, B): Cr = np.cov(C["Q"][:, q].T); up = np.maximum(1, np.sqrt(np.diag(B) / np.diag(Cr))); return Cr * np.outer(up, up) - Cr, np.sqrt(np.diag(B) / np.diag(Cr))
def reading(ft, speeds, P=print):
    L = load(); C = getcal(ft); S = skies(ft); sg = np.load(F_("pre", ft))["sg"]; a = A0[ft]; lv = speeds(L); R = weigh(L, lv, a); R0 = [x[:, :1] for x in R]; rng = np.random.default_rng([98, FT.index(ft)]); res = {}; dr = {}; P(f"\n==== {ft} ====")
    def tell(tag, n, K, hi, lo):
        o = judge(n, K); w, w2 = word(o, hi, lo), word(o, hi, lo, False); dr[tag] = fromdiscs(o["H"]); P(f"  {tag:<23}{w:<12} (trend rule aside: {w2:<11}) C {o['C']:6.1f} at {pname(o['at']):<9} G {o['G']:6.1f} (loss {o['loss']:+.3f}) none {o['none']:6.1f} | DO NOT over {hi:.1f}, DO IT under {lo:.1f} | gas trend {o['d'][1, 0]:+.4f} ({o['trend']:+.1f} errors) | beta allowed: " + "; ".join(f"{q} {fmt(v)}" for q, v in dr[tag].items()))
        res[tag] = dict({k: o[k] for k in ("C", "G", "loss", "none", "trend")}, word=w, word_trend_aside=w2, at=pname(o["at"]), hi=hi, lo=lo, allowed=dr[tag]); return o
    for q, tag in enumerate(SAMP):
        j = np.where(samples(L)[q])[0]; n = ten(L, R, sg, j); extra, up = widen(C, q, scatter(L, R0, sg, j, rng)); K, ln, _ = lines(C, S, q, extra); o = tell(tag, n, K, ln["hi"], ln["lo"]); res[tag]["discs"] = len(j)
        if q == 0:
            K0, ln0 = K, ln; P("    number, no broken   " + "".join(f"{v:>11}" for v in NAMES)); [P(f"    {k:<20}" + row(v)) for k, v in (("measured", n[:, 0]), ("zero", K["z"][:, 0]), ("less zero", o["d"][:, 0]), ("error", K["sd"][:, 0]))]; P("    in errors           " + row(o["d"][:, 0] / K["sd"][:, 0], "{:11.1f}")); P("    real scatter / skies" + row(up, "{:11.2f}"))
            for p in sorted({o["at"], at("NEAR", 1), at("R5", 1), at("R10", 1), at("PUSH", 1), at("NEAR", 4), at("PUSH", 4)}): P(f"    left at {pname(p):<12}" + row(o["d"][:, p])); P("       in errors        " + row(o["d"][:, p] / K["sd"][:, p], "{:11.1f}"))
            for w in PLACES: P(f"    {w}: misfit by beta " + "  ".join(f"{b:g}: {o['curve'][at(w, b)]:.1f}" for b in BG)); P(f"    {w}: with a free loss " + "  ".join(f"{b:g}: {o['H'][at(w, b)]:.1f}" for b in (0,) + BG))
            P("  lines and power with these errors"); show_lines(ln, P); res["numbers"] = dict(names=NAMES, measured=n[:, 0].tolist(), zero=K["z"][:, 0].tolist(), error=K["sd"][:, 0].tolist(), scatter=up.tolist(), curve=o["curve"].tolist(), H=o["H"].tolist()); res["power"] = ln["power"]
    for tag, (M, a_, kw) in changed(ft, L).items(): v = lv if M.ring is L.ring else speeds(M); tell(tag, ten(M, weigh(M, v, a_, **kw), sg, np.arange(M.n)), K0, ln0["hi"], ln0["lo"])
    w0 = res["ALL"]["word"]; dif = {k: v["word"] for k, v in res.items() if isinstance(v, dict) and "word" in v and v["word"] != w0}; opp = dict([("DO IT", "DO NOT"), ("DO NOT", "DO IT")]).get(w0); fr = [k for k, w in dif.items() if w == opp]
    P(f"  EDGES, {ft}: {w0}; rows with another word: {dif or 'none'}" + (f" -> FRAGILE {fr}" if fr else "; not FRAGILE"))
    c, l, d = want(ft), allow(ft), dr["ALL"]; ok, over = serve(c, l, d); num = "ONE NUMBER SERVES" if ok else "NO NUMBER SERVES ALL THREE"; P(f"  one number, {ft}: beta wanted by companions | allowed by light (best misfit, at) | allowed by discs | common")
    for w in PLACES: P(f"    {w:<5} {fmt(c[w]):<16} | {fmt(l[w]):<14} ({l[w][2]:.1f} at {l[w][3]:.2f}) | {fmt(d[w]):<14} | {fmt(over[w])}")
    P(f"  {num} {ok or ''}"); fl = {}
    def tryrow(tag, c_, l_, d_):
        k, _ = serve(c_, l_, d_)
        if set(k) != set(ok): fl[tag] = k
    for k, r_ in comp_rows(ft).items(): tryrow("companions: " + k, want(ft, r_), l, d)
    tryrow("companions: first program's number and reading line", want(ft, page=True), l, d); mn, rw = light_rows(ft); [tryrow("light: " + k, c, allow(ft, m), d) for k, m in rw.items()]; [tryrow("discs: " + k, c, l, v) for k, v in dr.items() if k != "ALL"]
    P("  rows that change at which places one number serves:"); [P(f"    {k}: {v or 'none'}") for k, v in fl.items()] or P("    none"); word_ = "DO NOT" if w0 == "DO NOT" or not ok else "DO IT" if w0 == "DO IT" and ok else "CANNOT TELL"
    P(f"  >>> LANE, {ft}: {word_} (edges {w0}{', FRAGILE' if fr else ''}; {num}{', FRAGILE' if fl else ''})"); res["verdict"] = dict(lane=word_, edges=w0, edges_fragile=fr, rows=dif, number=num, places=ok, number_rows=fl, companions=c, light=l, discs=d); return res
def read():
    t = sealed(); p = os.path.join(HERE, "exs1b.json"); assert not os.path.exists(p), "read already"; print("sealed", t, "; read", time.strftime("%Y-%m-%d %H:%M:%S %Z")); r = {ft: reading(ft, measured) for ft in FT}; json.dump(r, open(p, "w"), default=float)
    print("\nEXS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
def dry(ft, cause, s): b = np.random.default_rng([4243, s]); lev = b.normal(0, .035, 354); return reading(ft, lambda L: truth(L, cause, ft) + lev[L.D] + np.random.default_rng(s).normal(0, .03, len(L.r)))
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] in ("paper", "check", "lens", "seal", "read"): globals()[a[0]]()
    elif a[0] in ("pre", "comp", "light"): globals()[a[0]](a[1])
    elif a[0] == "cal": cal(a[1], int(a[2]), int(a[3]))
    elif a[0] == "sky": [sky(a[1], c) for c in a[2].split(",")]
    elif a[0] == "lines": report(a[1])
    elif a[0] == "dry": dry(a[1], a[2], int(a[3]))

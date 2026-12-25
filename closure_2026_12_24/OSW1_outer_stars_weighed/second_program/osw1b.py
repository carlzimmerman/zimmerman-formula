"""OSW1, second program (blind): do outer stars, heavier for their light than listed, make gas-rich discs look slow at their edge?
Written from the rules page and the data stores alone. Own disc integral, own fit, own made-up skies, own lines.
  check            sums against closed forms, the fit against itself (no measured speed beside the law)
  pre  F           per-disc sizes of error from made-up skies, footing F
  sky  F C [N]     N made-up skies of cause C on footing F
  rand F           spread from each disc's own errors alone; dry F C: a made-up sky through the reading
  lines F          zero points, errors, lines, power
  seal             sha256 of this file and RULES_B.md
  read             the one reading of the real discs (refuses without a valid seal)
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time, hashlib
sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_k] = "1"
import numpy as np; np.seterr(all="ignore")      # this Mac's matmul raises false alarms; every table is checked for finite numbers
from scipy.special import ellipk, ellipe, iv, kv, j1
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..", ".."); EXT = os.path.join(ROOT, "_external_data")
UNIT = 3.0856775814913673e19 / 1e6; A0 = dict(canonical=9.36e-11 * UNIT, alt=1.13e-10 * UNIT); FT = ("canonical", "alt")
G = 4.30091e-6; LN = math.log(10.0); EPS = 0.10; PRIOR = .25
SHAPES = ("RISE", "STEP2", "STEP3", "LATE")
KN = np.array([[0, .06, .12, .18, .25, .33, .42, .52], [0, .15, .3, .45, .6, .8, 1.0, 1.3], [0, .2, .4, .7, 1.0, 1.3, 1.6, 2.0], [0, .07, .14, .21, .28, .36, .44, .55]])
SN = np.array([-.9, -.7, -.5, -.35, -.2, -.1, 0., .1, .2]); S0 = 6
NKF = 27; KF = np.array([np.linspace(0, k[-1], NKF) for k in KN]); SF = np.round(np.arange(-.9, .2001, .025), 4); SF0 = int(np.argmin(abs(SF)))
NAMES = ("edge level", "edge gas", "edge mass", "edge reach", "mid level", "mid gas", "mid mass", "star level", "star gas", "star mass")
SAMP = ("ALL", "SPARC", "Ap+WAL", "old", "new", "M>9.5", "tilt45-75", "no bulge", "reach>=3")

# ---------- heavier outer stars: the extra pull of a thin exponential disc ----------
def g_of(shape, u): return dict(RISE=np.clip(u, 1, 5) - 1, STEP2=(u >= 2) * 1.0, STEP3=(u >= 3) * 1.0, LATE=np.clip(u, 3, 8) - 3)[shape]
A_ = np.arange(.0025, 20, .005)                           # ring radii in disc lengths, middles of cells: edges of the steps fall on cell walls
UG = np.exp(np.linspace(math.log(.02), math.log(70), 700)); LU0, DLU = math.log(.02), math.log(70 / .02) / 699
def kernel(eps, U=UG):
    R, a = U[:, None], A_[None]; q = (R + a) ** 2 + eps ** 2; m = 4 * R * a / q; d = (R - a) ** 2 + eps ** 2
    return (ellipk(m) + (R * R - a * a - eps * eps) / d * ellipe(m)) / (np.pi * np.sqrt(q))   # V^2 of a unit-mass ring (G = Rd = 1), seen eps above its plane
def table(eps=EPS):
    K = kernel(eps) * (A_ * np.exp(-A_) * .005); return np.array([[K @ (10 ** (k * g_of(s, A_)) - 1) for k in KN[i]] for i, s in enumerate(SHAPES)])   # shape, k, u
TAB = None
def tab():
    global TAB
    if TAB is None: t = table(); TAB = np.concatenate([t[0, :1], t[:, 1:].reshape(-1, len(UG))])     # 1 + 4 x 7 places in k
    return TAB
def place(i, j): return 0 if j == 0 else 1 + 7 * i + (j - 1)
def ext(T, u):                                            # T (places, u) at u (rings) -> (rings, places)
    x = np.clip((np.log(u) - LU0) / DLU, 0, 698.999); i = x.astype(int); w = x - i; return (T[..., i] * (1 - w) + T[..., i + 1] * w).T
def ext_at(shape, k, u): return ext((kernel(EPS) * (A_ * np.exp(-A_) * .005)) @ (10 ** (k * g_of(shape, A_)) - 1), u)
def freeman(u): y = u / 2; return u * u / 2 * (iv(0, y) * kv(0, y) - iv(1, y) * kv(1, y))
FRT = None
def fr(u):
    global FRT
    if FRT is None: FRT = freeman(np.minimum(UG, 60.)) * np.maximum(UG / 60., 1) ** -1
    return ext(FRT, u)

# ---------- discs ----------
class Discs: pass
def load(drop_last=False, images=False):
    d = dict(np.load(os.path.join(EXT, "rgo1_rings.npz"))); fb = np.load(os.path.join(EXT, "dsp1_layout.npz"))["fb"]
    ok = (d["inc"] >= 30) & (d["inter"] == 0) & (np.log10(10 ** d["ms"] + 10 ** d["mg"]) >= 9); J = np.where(ok)[0]; assert len(J) == 354
    L = Discs(); L.n = len(J); L.name = d["name"][J]; [setattr(L, k, d[k][J].astype(float)) for k in ("ms", "mg", "Rd", "inc", "ei", "eD", "src", "new")]; L.fb = fb[J].copy(); L.hasim = np.isfinite(d["Rdi"][J])
    st = d["st"].copy()
    if images:
        im = np.isfinite(d["sti"]); st[im] = d["sti"][im]; L.Rd = np.where(L.hasim, d["Rdi"][J], L.Rd)
    ins, insd, mid, edge = [], [], [], []
    for q, j in enumerate(J):
        h = np.where(d["id"] == j)[0]
        if drop_last: h = h[:-1]
        r = d["r"][h]; a = h[(r >= d["Rd"][j]) & (r <= .5 * r[-1])]; ins += list(a); insd += [q] * len(a); mid.append(h[:-1][np.argmin(abs(r[:-1] / r[-1] - .7))]); edge.append(h[-1])
    h = np.array(ins + mid + edge); L.ni = len(ins); L.dsc = np.concatenate([insd, np.arange(L.n), np.arange(L.n)]).astype(int)
    L.r, L.st, L.gs, L.shc, L.sha = d["r"][h], np.maximum(st[h], 1.), d["gs"][h], d["shc"][h], d["sha"][h]; L.logV = np.log10(d["V"][h]); L.erel = np.minimum(d["eV"][h] / d["V"][h], .5) / LN
    L.t = L.r / L.r[-L.n:][L.dsc]; L.has = np.bincount(L.dsc[:L.ni], minlength=L.n) > 0; L.who = np.where(L.has)[0]; L.start = np.concatenate([[0], np.cumsum(np.bincount(L.dsc[:L.ni], minlength=L.n)[L.has])[:-1]])
    L.tilt = np.radians(L.ei) / np.tan(np.radians(np.minimum(L.inc, 89.))) / LN; L.shift = 0.; return L
def copy(L, **k): M = Discs(); M.__dict__.update(L.__dict__); M.__dict__.update(k); return M
def total(ms, mg): return np.log10(10 ** ms + 10 ** mg)
def share(ms, mg): m = total(ms, mg); return mg - ms - np.polyval(np.polyfit(m - 10, mg - ms, 2), m - 10)
def samples(L): m = total(L.ms, L.mg); reach = L.r[-L.n:] / L.Rd; return [np.ones(L.n, bool), L.src == 0, L.src > 0, L.new == 0, L.new == 1, m >= 9.5, (L.inc >= 45) & (L.inc <= 75), L.fb == 0, reach >= 3]

def lawV2(b, r, a): return .5 * (b + np.sqrt(b * b + 4 * a * r * b))

# ---------- each disc weighs its own stars inside, the law forecasts outside ----------
def residuals(L, logV, a0, kp=None, sv=SN):
    """edge and 0.7-ring misses (dex) and star factor (dex) for every place (k-place x s): arrays (discs, places)"""
    T = tab() if kp is None else tab()[kp]; assert np.isfinite(T).all(); nk, ns = len(T), len(sv); D = L.dsc; H = (1 - L.fb) * 10 ** L.ms * G / L.Rd
    star = np.repeat(L.st[:, None] + ext(T, L.r / L.Rd[D]) * H[D][:, None], ns, 1); ar = 4 * a0 * L.r[:, None] * np.tile(10 ** np.asarray(sv, float), nk)[None]; gs = L.gs[:, None]
    ni = L.ni; di = D[:ni]; w = 1 / (L.erel[:ni] ** 2 + .02 ** 2); add = lambda q: np.add.reduceat(q, L.start, 0); sw = add(w)[:, None]; pen = 1 / (1 / (L.tilt[L.who] ** 2 + .03 ** 2)[:, None] + sw)
    pos = np.searchsorted(L.who, di); w = w[:, None]; f = np.zeros((len(L.who), nk * ns)); y = (logV[:ni] - (L.shift[:ni] if np.ndim(L.shift) else 0.))[:, None]; si, ai, gi = star[:ni], ar[:ni], gs[:ni]
    for it in range(7):
        S = si * 10 ** f[pos]; b = np.maximum(S + gi, 1.); q = np.sqrt(b * b + ai * b); V2 = .5 * (b + q); dl = .25 * (1 + (b + .5 * ai) / q) / V2 * S; res = y - .5 * np.log10(V2)
        wd, wr = w * dl, w * res; a1, a2 = add(wd), add(wr); A = add(wd * dl) - a1 * a1 * pen + 1 / PRIOR ** 2; B = add(wd * res) - a1 * a2 * pen - f / PRIOR ** 2; f = f + np.clip(B / A, -.4, .4)
        if abs(B / A).max() < 1e-4: break
    F = np.zeros((L.n, nk * ns)); F[L.who] = f; out = []
    for h in (slice(ni + L.n, None), slice(ni, ni + L.n)):
        b = np.maximum(star[h] * 10 ** F + gs[h], 1.); out.append((logV[h] - (L.shift[h] if np.ndim(L.shift) else 0.))[:, None] - .5 * np.log10(.5 * (b + np.sqrt(b * b + ar[h] * b))))
    return out[0], out[1], F

def linfit(X, w, c, Y, it=3):
    P = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T); B = P @ Y; c = c[:, None]
    for _ in range(it): m = X @ B; B = P @ (m + np.clip(Y - m, -c, c))
    return B
def ten(L, R, sg, mask, idx=None):
    """ten numbers (10, places) of a sample; sg = per-disc errors (edge, mid, star)"""
    j = np.where(mask)[0] if idx is None else idx; x, m, re = L.x[j], L.m[j], np.log10(L.r[-L.n:] / L.Rd)[j]; out = []
    for i, Y in enumerate(R):
        q = j if i < 2 else j[L.has[j]]; k = slice(None) if i < 2 else L.has[j]; tot = np.sqrt(sg[i][q] ** 2 + .03 ** 2); w = 1 / tot ** 2; c = 2.5 * tot; cen = lambda v: v[k] - (w * v[k]).sum() / w.sum(); X = np.stack([np.ones(len(q)), cen(x), cen(m)], 1); y = Y[q]
        out.append(linfit(X, w, c, y))
        if i == 0: out.append(linfit(np.column_stack([X, cen(re)]), w, c, y)[3:])
    return np.concatenate(out)

# ---------- made-up skies ----------
SH = dict(star=.08, gas=.04, dist=.025, step=.05, tilt=.05, speed=.01, size=.04)       # shared by all discs: star mass, gas mass, distance (dex), star mass in step with gas share, with total mass (per factor ten), speeds, star sizes
OWN = dict(star=.15, gas=.08, size=.06, level=.03, drift=.03, ring=.02)                # each disc its own
CAUSES = ("law", "field", "weak", "loss", "lossweak", "halo", "halofit", "RISE", "STEP2", "STEP3", "RISEw", "STEP2w", "STEP3w"); OUTER = dict(RISE=("RISE", .28), STEP2=("STEP2", .55), STEP3=("STEP3", 1.0)); WEAK = -.3; LOSS = .054
def with_x(L): L.m = total(L.ms, L.mg); L.x = share(L.ms, L.mg); return L
def halo_logM(ms):
    M = np.linspace(9.5, 15.5, 1200); x = 10 ** (M - 11.59); y = M + np.log10(2 * .0351 / (x ** -1.376 + x ** .608)); return np.interp(ms, y, M)     # Moster and others 2013, today, upside down
def halo_V2(L, dM, dc):
    lM = halo_logM(L.ms) + dM; c = 10 ** (.905 - .101 * (lM + math.log10(.7) - 12) + dc); H = .07; rho = 3 * H * H / (8 * math.pi * G); r2 = (3 * 10 ** lM / (4 * math.pi * 200 * rho)) ** (1 / 3); mu = lambda y: np.log1p(y) - y / (1 + y)   # Dutton and Maccio 2014
    return G * 10 ** lM[L.dsc] * mu((c / r2)[L.dsc] * L.r) / mu(c)[L.dsc] / L.r
HF = {}
def halofit(L, ft):
    if ft not in HF:
        from scipy.optimize import least_squares
        e = slice(-L.n, None); base = .5 * np.log10(lawV2(np.maximum(L.st + L.gs, 1.), L.r, A0[ft]))[e]; f = lambda p: .5 * np.log10(np.maximum(L.st + L.gs, 1.) + halo_V2(L, p[0] + p[1] * (L.m - 10), 0.))[e] - base; HF[ft] = least_squares(f, [0., 0.], loss="soft_l1", f_scale=.05).x
    return HF[ft]
def true_logV(L, cause, ft, rng=None, c=None):
    b = np.maximum(L.st + L.gs, 1.); a = A0[ft]; n = (lambda s: rng.normal(0, s, L.n)) if rng is not None else (lambda s: np.zeros(L.n))
    if cause.startswith("halo"): p = halofit(L, ft) if cause == "halofit" else (0., 0.); return .5 * np.log10(b + halo_V2(L, p[0] + p[1] * (L.m - 10) + n(.15), n(.11)))
    k = cause[:-1] if cause[:-1] in OUTER else cause
    if k in OUTER: b = np.maximum(b + ext_at(*OUTER[k], L.r / L.Rd[L.dsc]) * ((1 - L.fb) * 10 ** L.ms * G / L.Rd)[L.dsc], 1.)
    v = .5 * np.log10(lawV2(b, L.r, a * 10 ** (WEAK if cause in ("weak", "lossweak") or k != cause else 0.)))
    if cause == "field": v = v + (L.shc if ft == "canonical" else L.sha)
    if cause.startswith("loss"): v = v - (LOSS if c is None else c) * L.x[L.dsc] * np.clip((L.t - .3) / .7, 0, 1)
    return v
def observe(L, lv, rng=None, shared=None):
    """what the listed tables would say of a true sky; shared = dict of common errors (dex)"""
    s = dict.fromkeys(SH, 0.) if shared is None else shared; n = (lambda k: rng.normal(0, 1, k)) if rng is not None else np.zeros; N, D = L.n, L.dsc
    es = OWN["star"] * n(N) + s["star"] + s["step"] * L.x + s["tilt"] * (L.m - 10); eg = OWN["gas"] * n(N) + s["gas"]; ed = L.eD / LN * n(N) + s["dist"]; ez = OWN["size"] * n(N) + s["size"]
    u = L.r / L.Rd[D]; fbd = L.fb[D]; O = copy(L, r=L.r * 10 ** ed[D], Rd=L.Rd * 10 ** (ed + ez), ms=L.ms + 2 * ed + es, mg=L.mg + 2 * ed + eg, gs=L.gs * 10 ** (ed + eg)[D], st=L.st * 10 ** (ed + es)[D] * (fbd + (1 - fbd) * fr(u * 10 ** -ez[D]) * 10 ** -ez[D] / fr(u)))
    i2 = np.clip(L.inc + L.ei * n(N), 15, 165); lev = np.log10(np.sin(np.radians(L.inc)) / np.sin(np.radians(i2))) + OWN["level"] * n(N) + s["speed"]
    return with_x(O), lv + lev[D] + OWN["drift"] * n(N)[D] * L.t + np.sqrt(L.erel ** 2 + (OWN["ring"] if rng is not None else 0) ** 2) * n(len(lv))
def draw(rng): return {k: rng.normal(0, v) for k, v in SH.items()}
def seed(ft, cause): return [20261225, FT.index(ft), CAUSES.index(cause) if cause in CAUSES else 99]
fpre = lambda ft: os.path.join(EXT, f"osw1b_pre_{ft}.npz"); fsky = lambda ft, c: os.path.join(EXT, f"osw1b_sky_{ft}_{c}.npy"); frand = lambda ft: os.path.join(EXT, f"osw1b_rand_{ft}.npz")

def pre(ft, N=200):
    L = with_x(load()); rng = np.random.default_rng(seed(ft, "pre")); lv = true_logV(L, "law", ft); R = [[], [], []]
    for i in range(N): O, v = observe(L, lv, rng); [R[q].append(y[:, 0]) for q, y in enumerate(residuals(O, v, A0[ft], [0], [0.]))]
    sg = [.5 * np.subtract(*np.percentile(np.array(r), (84.13, 15.87), axis=0)) for r in R]; np.savez(fpre(ft), sg=np.array(sg)); print(ft, "per-disc error 16/50/84 per cent, dex: edge, 0.7 ring, star factor", [np.round(np.percentile(s[L.has], (16, 50, 84)), 3).tolist() for s in sg])
def rand(ft, N=400):
    """spread of the ten numbers from each disc's own errors alone (no shared errors), every sample: what redraws of the discs should show"""
    L = with_x(load()); sg = np.load(fpre(ft))["sg"]; rng = np.random.default_rng(seed(ft, "pre") + [7]); S = samples(L); lv = true_logV(L, "law", ft); T = []
    for i in range(N): O, v = observe(L, lv, rng); r = residuals(O, v, A0[ft], [0], [0.]); T.append([ten(O, r, sg, m)[:, 0] for m in S])
    T = np.array(T); np.savez(frand(ft), C=np.array([np.cov(T[:, q].T) for q in range(len(S))])); O, v = observe(L, lv, rng); B = redraws(O, residuals(O, v, A0[ft], [0], [0.]), sg, S[0], rng); print(ft, "ALL: spread over skies", np.round(T[:, 0].std(0), 4), "; 400 redraws of one sky", np.round(np.sqrt(np.diag(B)), 4))
def redraws(L, R, sg, mask, rng, N=400): j = np.where(mask)[0]; return np.cov(np.array([ten(L, R, sg, None, rng.choice(j, len(j)))[:, 0] for _ in range(N)]).T)
def sky(ft, cause, N=160):
    L = with_x(load()); sg = np.load(fpre(ft))["sg"]; rng = np.random.default_rng(seed(ft, cause)); lv0 = None; out = np.zeros((N, len(SAMP), 10, 29, len(SN)), np.float32); t = time.time(); S = samples(L)
    for i in range(N):
        lv = true_logV(L, cause, ft, rng) if cause.startswith("halo") else (lv0 if lv0 is not None else true_logV(L, cause, ft)); lv0 = lv; O, v = observe(L, lv, rng, draw(rng)); R = residuals(O, v, A0[ft])
        for q, m in enumerate(S): out[i, q] = ten(O, R, sg, m).reshape(10, 29, len(SN))
    np.save(fsky(ft, cause), out); print(ft, cause, N, "skies", round((time.time() - t) / N, 2), "s each", flush=True)

# ---------- misfit ----------
WS = CubicSpline(SN, np.eye(len(SN)))(SF); WK = [CubicSpline(KN[i], np.eye(8))(KF[i]) for i in range(4)]; IDX = [[place(i, j) for j in range(8)] for i in range(4)]
def fine(n):                                             # (..., 10, 29, ns) -> (..., 10, 4 shapes, k, s)
    n = n.astype(float); return np.stack([np.einsum("ab,...bc,dc->...ad", WK[i], n[..., IDX[i], :], WS) for i in range(4)], -3).astype(np.float32)
def zero_at(Z):                                           # what listed errors leave over by themselves, place by place: (10, 4, k, s)
    z = np.repeat(Z["law"][:, None], 4, 1)[:, :, None, None] + np.zeros((1, 4, NKF, len(SF))); fs = np.clip(SF / WEAK, 0, 1.5)
    for i, s in enumerate(SHAPES[:3]): fk = np.clip(KF[i] / OUTER[s][1], 0, 1.5); z[:, i] += (Z[s] - Z["law"])[:, None, None] * fk[None, :, None]
    return z + (Z["weak"] - Z["law"])[:, None, None, None] * fs
def shared_J(L, ft, sg, mask):
    lv = true_logV(L, "law", ft); f = lambda O, v: ten(O, residuals(O, v, A0[ft], [0], [0.]), sg, mask)[:, 0]; base = f(*observe(L, lv)); J = []
    for k, e in SH.items(): q = {a: (e if a == k else 0.) for a in SH}; m = {a: -q[a] for a in SH}; J.append((f(*observe(L, lv, None, q)) - f(*observe(L, lv, None, m))) / 2)
    t = (f(*observe(L, true_logV(L, "loss", ft, c=.03))) - base) / .03; return np.array(J).T, t
KEEP = dict(all=np.arange(10), slopes=np.array([1, 2, 3, 5, 6, 8, 9]), levels=np.array([0, 4, 7]))
def cov_at(C, extra=None):
    """errors place by place: heavier outer stars carry their own scatter (star sizes, steps). C[cause] -> roots of the inverse (4, k, a, b) and the diagonal"""
    e = 0. if extra is None else extra; W = np.zeros((4, NKF, 10, 10)); out = np.zeros((4, NKF, 10, 10))
    for i, n in enumerate(SHAPES):
        for k in range(NKF):
            if n == "LATE": c = C["law"]
            else:
                f = min(KF[i, k] / OUTER[n][1], 1.5) ** 2; c = C["law"] * (1 - min(f, 1)) + C[n] * min(f, 1)
                if f > 1: w, U = np.linalg.eigh(C[n] - C["law"]); c = c + (f - 1) * (U * np.maximum(w, 0)) @ U.T
            out[i, k] = c + e
    return out
def ready(cal, extra=None, use=None):
    u = np.arange(10) if use is None else use; CP = cov_at(cal["C"], extra); W = np.array([[np.linalg.cholesky(np.linalg.inv(CP[i, k][np.ix_(u, u)])).T for k in range(NKF)] for i in range(4)])
    return dict(cal, u=u, CP=CP, W=W, sd=np.sqrt(CP[:, :, 1, 1]))
def judge(n, cal, full=False):
    """n (10, 4, k, s) fine numbers -> for each question: M, best, loss best, no-outer-stars best, trend in errors"""
    u, W = cal["u"], cal["W"]; d = n - cal["z"]; X = (np.einsum("ikab,biks->aiks", W, d[u]) ** 2).sum(0); gone = abs(d[1]) <= cal["sd"][:, :, None]; gone[:, 0] = False; out = {}
    w0 = W[0, 0]; t = w0 @ cal["t"][u]; d0 = w0 @ d[u][:, 0, 0]; bt = t @ d0; tt = t @ t; Xl = X[0, 0] - bt ** 2 / tt; trend = d[1, 0, 0, SF0] / cal["sd"][0, 0]
    for q, sl in (("record", slice(SF0, SF0 + 1)), ("free", slice(None))):
        x, g = X[:, :, sl], gone[:, :, sl]; xm = np.where(g, x, np.inf); i = np.unravel_index(np.argmin(xm), xm.shape); ib = np.unravel_index(np.argmin(x), x.shape); s = SF[sl]; il = int(np.argmin(Xl[sl]))
        out[q] = dict(M=float(xm[i]), at=(SHAPES[i[0]], round(float(KF[i[0], i[1]]), 3), float(s[i[2]])), best=float(x[ib]), best_at=(SHAPES[ib[0]], round(float(KF[ib[0], ib[1]]), 3), float(s[ib[2]])), loss=float(Xl[sl][il]), loss_c=float(bt[sl][il] / tt), loss_s=float(s[il]), none=float(X[0, 0, sl].min()), none_s=float(s[int(np.argmin(X[0, 0, sl]))]), trend=float(trend))
        if full:
            sh = {}
            for a in range(4): m = np.unravel_index(np.argmin(xm[a]), xm[a].shape); sh[SHAPES[a]] = (float(xm[a][m]), round(float(KF[a, m[0]]), 3), float(s[m[1]]), float(x[a].min()))
            out[q]["shape"] = sh; e = np.sqrt(np.diag(cal["CP"][i[0], i[1]])); out[q]["d"] = d[:, i[0], i[1], sl][:, i[2]].tolist(); out[q]["pull"] = (d[:, i[0], i[1], sl][:, i[2]] / e).tolist()
    return out
def word(o, hi, lo):
    if o["trend"] > -2: return "NO TREND"
    no = o["M"] > hi and o["M"] - min(o["best"], o["loss"]) > 9; yes = o["M"] < lo and o["none"] - o["M"] >= 9
    return "DO NOT" if no and not yes else "DO IT" if yes and not no else "CANNOT TELL"
TRUE_ = dict(record=("RISE", "STEP2", "STEP3"), free=("RISE", "STEP2", "STEP3", "RISEw", "STEP2w", "STEP3w")); RIVAL = dict(record=("loss", "lossweak", "halo", "halofit", "weak", "field"), free=("loss", "lossweak", "halo", "halofit"))     # free: causes with no trend of their own are kept out by the second condition
def lines(F, cal, extra=None, rng=None, use=None):
    """F[cause] = fine numbers (sky, 10, 4, k, s); extra = covariance to add when the real scatter is larger"""
    if extra is not None: w, U = np.linalg.eigh(extra); root = U * np.sqrt(np.maximum(w, 0))
    K = ready(cal, extra, use)
    J = {c: [judge(n if extra is None else n + (root @ rng.normal(size=10))[:, None, None, None], K) for n in F[c]] for c in F}; res = {}
    for q in ("record", "free"):
        hi = max(np.percentile([o[q]["M"] for o in J[c]], 97.5, method="higher") for c in TRUE_[q]); lo = []
        for c in RIVAL[q]:
            v = [o[q]["M"] for o in J[c] if o[q]["trend"] <= -2]
            if len(v) >= 20: lo.append((float(np.percentile(v, 2.5, method="lower")), c))
        lo, who = min(lo); res[q] = dict(hi=float(hi), lo=lo, lo_from=who, words={c: {w: round(float(np.mean([word(o[q], hi, lo) == w for o in J[c]])), 3) for w in ("DO IT", "DO NOT", "CANNOT TELL", "NO TREND")} for c in F}, medM={c: round(float(np.median([o[q]["M"] for o in J[c]])), 1) for c in F})
    return res
def calibrate(L, ft, q, raw, sg):
    """zero points, errors of sample q from the skies"""
    mask = samples(L)[q]; J, t = shared_J(L, ft, sg, mask); at = lambda c, k, s: raw[c][:, q, :, k, s].astype(float)
    Z = dict(law=np.median(at("law", 0, S0), 0)); f = {c: fine(raw[c][:, q]) for c in raw}
    si = int(np.argmin(abs(SF - WEAK))); Z["weak"] = np.median(f["weak"][:, :, 0, 0, si], 0)
    for i, s in enumerate(SHAPES[:3]): Z[s] = np.median(f[s][:, :, i, int(np.argmin(abs(KF[i] - OUTER[s][1]))), SF0], 0)
    C = {"law": np.cov(at("law", 0, S0).T)}; C.update({s: np.cov(f[s][:, :, i, int(np.argmin(abs(KF[i] - OUTER[s][1]))), SF0].astype(float).T) for i, s in enumerate(SHAPES[:3])}); C = {k: v * 1.06 for k, v in C.items()}     # 1.06: ten numbers from 160 skies
    return dict(z=zero_at(Z), Z=Z, t=t, C=C, Cs=J @ J.T, Cr=np.load(frand(ft))["C"][q]), f
def report(ft):
    L = with_x(load()); sg = np.load(fpre(ft))["sg"]; raw = {c: np.load(fsky(ft, c)) for c in CAUSES}; cal, f = calibrate(L, ft, 0, raw, sg); C = cal["C"]["law"]; sd = np.sqrt(np.diag(C)); P = print
    P(f"\n== {ft}: {raw['law'].shape[0]} skies per cause, ALL =="); P("number        " + "".join(f"{n:>12}" for n in NAMES)); P("zero (law)    " + "".join(f"{v:12.4f}" for v in cal["Z"]["law"])); P("error         " + "".join(f"{v:12.4f}" for v in sd)); P("of it shared  " + "".join(f"{math.sqrt(v):12.4f}" for v in np.diag(cal["Cs"]))); P("of it random  " + "".join(f"{v:12.4f}" for v in np.sqrt(np.diag(cal["Cr"])))); [P(f"error {k:<8}" + "".join(f"{math.sqrt(v):12.4f}" for v in np.diag(cal["C"][k]))) for k in SHAPES[:3]]
    for c in ("weak", "RISE", "STEP2", "STEP3"): P(f"zero moves {c:<6}" + "".join(f"{v:12.2f}" for v in (cal["Z"][c] - cal["Z"]["law"]) / sd), "(errors)")
    P("median at the listed place, less zero, dex"); [P(f"{c:<14}" + "".join(f"{v:12.4f}" for v in np.median(raw[c][:, 0, :, 0, S0], 0) - cal["Z"]["law"])) for c in CAUSES]
    X = np.linalg.inv(C); K = ready(cal); d = raw["law"][:, 0, :, 0, S0] - cal["Z"]["law"]; P("law skies, misfit at the true place: mean", round(float(np.einsum("ij,jk,ik->i", d, X, d).mean()), 1), "for ten numbers")
    for c in ("RISEw", "STEP2w", "STEP3w", "STEP3"):
        i = SHAPES.index(OUTER[c.rstrip("w")][0]); k = int(np.argmin(abs(KF[i] - OUTER[c.rstrip("w")][1]))); s = int(np.argmin(abs(SF - WEAK))) if c.endswith("w") else SF0; d = f[c][:, :, i, k, s] - cal["z"][:, i, k, s]; P(f"{c} skies, misfit at the true place: mean", round(float(((d @ K["W"][i, k].T) ** 2).sum(1).mean()), 1))
    r = lines(f, cal)
    for q in r:
        P(f"-- law's strength {q}: DO NOT above M = {r[q]['hi']:.1f}; DO IT below M = {r[q]['lo']:.1f} (set by {r[q]['lo_from']})"); [P(f"   true {c:<9} median M {r[q]['medM'][c]:7.1f}  " + "  ".join(f"{w} {100 * p:5.1f} %" for w, p in r[q]["words"][c].items())) for c in CAUSES]
    return r
def check():
    P = print; u = np.array([.5, 1, 2.2, 4, 8, 15]); w = A_ * np.exp(-A_) * .005
    P("plain exponential disc against the closed form (Bessel), my ring sum at height 0.005 lengths (the height itself takes off about u z exp(-u) of V^2), ratio:", np.round(kernel(.005, u) @ w / freeman(u), 4)); q = np.linspace(1e-5, 200, 4000001); f = q / (1 + q * q) ** 1.5 * np.exp(-q * EPS); P(f"the same at height {EPS} against a Hankel sum, ratio:", np.round(kernel(EPS, u) @ w / np.array([a * np.trapz(f * j1(q * a), q) for a in u]), 5))
    q = np.linspace(1e-5, 150, 600001)
    for s, k in (("RISE", .28), ("STEP2", .55), ("STEP3", 1.), ("LATE", .43)):
        e = 10 ** (k * g_of(s, A_)) - 1; m = (w * e).sum(); far = float(ext_at(s, k, np.array([60.]))[0]) * 60 / m; P(f"{s} k={k}: extra mass over the disc's {m:.2f}; far pull over point mass {far:.4f}; extra V^2 at 1, 2, 3, 5, 8 lengths over the plain disc's:", np.round(ext_at(s, k, np.array([1., 2, 3, 5, 8])) / freeman(np.array([1., 2, 3, 5, 8])), 2))
        if s != "LATE":
            from scipy.special import j0
            uu = np.array([1.5, 2.6, 3.7, 6.]); Sq = np.array([(w * e * j0(z * A_)).sum() for z in q[::200]]); Sq = CubicSpline(q[::200], Sq)(q); P("   against a Hankel sum, ratio:", np.round(ext_at(s, k, uu) / np.array([a * np.trapz(q * Sq * j1(q * a) * np.exp(-q * EPS), q) for a in uu]), 4))
    L = with_x(load()); P("discs", L.n, "inner rings", L.ni, "without inner rings", int((~L.has).sum()), "samples", dict(zip(SAMP, [int(m.sum()) for m in samples(L)]))); m = L.m - 10; P("usual gas share at total mass, mg - ms = c0 + c1 m + c2 m^2, m = total - 10:", np.round(np.polyfit(m, L.mg - L.ms, 2)[::-1], 3), "scatter", round(float(L.x.std()), 3))
    for ft in FT:                                          # the fit finds the truth back on skies without errors
        for c, i, s in (("law", 0, 0.), ("weak", 0, WEAK)): R = residuals(L, true_logV(L, c, ft), A0[ft], [0], [s]); P(ft, c, "no errors, at the true place: largest miss", [float(f"{abs(r).max():.1e}") for r in R])
        P(ft, "halofit shift of halo mass (dex; per factor ten of total mass):", np.round(halofit(L, ft), 3))
# ---------- the reading ----------
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def store(): return sorted([fpre(f) for f in FT] + [frand(f) for f in FT] + [fsky(f, c) for f in FT for c in CAUSES])
def seal(): json.dump(dict(time=time.strftime("%Y-%m-%d %H:%M:%S %Z"), **{"osw1b.py": sha(os.path.join(HERE, "osw1b.py")), "RULES_B.md": sha(os.path.join(HERE, "RULES_B.md")), "skies": {os.path.basename(p): sha(p) for p in store()}}), open(os.path.join(HERE, "SEAL.json"), "w"), indent=1); print("sealed")
def sealed():
    q = json.load(open(os.path.join(HERE, "SEAL.json"))); assert all(q[k] == sha(os.path.join(HERE, k)) for k in ("osw1b.py", "RULES_B.md")) and all(q["skies"][os.path.basename(p)] == sha(p) for p in store()), "seal broken"; return q["time"]
def rows_changed(ft, L):
    s = 10 ** .15; sh = lambda M: copy(M, shift=M.shc if ft == "canonical" else M.sha); I = load(images=True)
    return {"full field equation": sh(L), "last ring out": with_x(load(drop_last=True)), "stars 0.15 heavier": with_x(copy(L, ms=L.ms + .15, st=L.st * s)), "stars 0.15 lighter": with_x(copy(L, ms=L.ms - .15, st=L.st / s)), "gas 0.15 heavier": with_x(copy(L, mg=L.mg + .15, gs=L.gs * s)), "star discs from images": with_x(I)}
def reading(ft, speeds):
    """speeds(L) -> log10 V on the rings of L; the only door through which a measured speed comes in"""
    P = print; L = with_x(load()); sg = np.load(fpre(ft))["sg"]; raw = {c: np.load(fsky(ft, c)) for c in CAUSES}; S = samples(L); R = residuals(L, speeds(L), A0[ft]); R0 = [r[:, S0:S0 + 1] for r in R]; rng = np.random.default_rng(seed(ft, "read")); keep = {}; res = {}
    def show(tag, n, K, ln, full=False):
        o = judge(n, K, full); w = {q: word(o[q], ln[q]["hi"], ln[q]["lo"]) for q in o}
        for q in o: x = o[q]; P(f"  {tag:<23}{q:<7} {w[q]:<12} M {x['M']:7.1f} at {x['at'][0]:<5} k {x['at'][1]:.2f} s {x['at'][2]:+.2f} | lines DO NOT > {ln[q]['hi']:.1f}, DO IT < {ln[q]['lo']:.1f} | best {x['best']:.1f} ({x['best_at'][0]} {x['best_at'][1]:.2f}, {x['best_at'][2]:+.2f}) no outer stars {x['none']:.1f} (s {x['none_s']:+.2f}) loss {x['loss']:.1f} (c {x['loss_c']:+.3f}, s {x['loss_s']:+.2f}) | gas trend {n[1, 0, 0, SF0]:+.4f}, {x['trend']:+.1f} errors from zero")
        res[tag] = {q: dict(word=w[q], hi=ln[q]["hi"], lo=ln[q]["lo"], **o[q]) for q in o}; return o
    P(f"\n==== {ft} ====")
    for q, tag in enumerate(SAMP):
        cal, f = calibrate(L, ft, q, raw, sg); n = fine(ten(L, R, sg, S[q]).reshape(10, 29, len(SN))); B = redraws(L, R0, sg, S[q], rng); ra = np.maximum(1, np.sqrt(np.diag(B) / np.diag(cal["Cr"]))); ex = cal["Cr"] * np.outer(ra, ra) - cal["Cr"]; ln = lines(f, cal, ex, rng); K = ready(cal, ex); o = show(tag, n, K, ln, q == 0)
        res[tag]["n_discs"] = int(S[q].sum())
        if q == 0:
            keep = dict(K=K, ln=ln); sd = np.sqrt(np.diag(K["CP"][0, 0])); z = cal["z"][:, 0, 0, SF0]; P("  number                 " + "".join(f"{v:>12}" for v in NAMES)); [P(f"  {a:<23}" + "".join(f"{v:12.4f}" for v in b)) for a, b in (("measured, s = 0, k = 0", n[:, 0, 0, SF0]), ("zero", z), ("less zero", n[:, 0, 0, SF0] - z), ("error with real scatter", sd))]; P("  less zero, in errors   " + "".join(f"{v:12.1f}" for v in (n[:, 0, 0, SF0] - z) / sd)); P("  real scatter over skies" + "".join(f"{v:12.2f}" for v in np.sqrt(np.diag(B) / np.diag(cal["Cr"]))))
            for w in o: P(f"  best place with outer stars where the trend is gone, {w}: less zero, dex" + "".join(f"{v:9.3f}" for v in o[w]["d"])); P("     in errors                                                          " + "".join(f"{v:9.1f}" for v in o[w]["pull"])); P("     by shape (M, k, s, best without the demand):", {a: tuple(round(v, 2) for v in b) for a, b in o[w]["shape"].items()})
            for w in ln: P(f"  power with these errors, {w}:", {c: ln[w]["words"][c] for c in CAUSES})
            res["ALL_numbers"] = dict(names=NAMES, measured=n[:, 0, 0, SF0].tolist(), zero=z.tolist(), error=sd.tolist(), scatter_ratio=np.sqrt(np.diag(B) / np.diag(cal["Cr"])).tolist()); res["power"] = {w: ln[w]["words"] for w in ln}
        del f, cal
    for tag, M in rows_changed(ft, L).items(): show(tag, fine(ten(M, residuals(M, speeds(M), A0[ft]), sg, S[0]).reshape(10, 29, len(SN))), keep["K"], keep["ln"])
    for q in ("record", "free"):
        w0 = res["ALL"][q]["word"]; dif = {k: v[q]["word"] for k, v in res.items() if isinstance(v, dict) and q in v and k not in ("ALL", "power") and v[q]["word"] not in (w0, "CANNOT TELL")}; P(f"  >>> {ft}, law's strength {q}: {w0}" + ("; other words in rows: " + str(dif) if dif else "; no row gives another word") + (" -> FRAGILE" if w0 != "CANNOT TELL" and any(v != "NO TREND" for v in dif.values()) else "")); res["verdict_" + q] = dict(word=w0, rows=dif)
    return res
def read(): t = sealed(); print("sealed", t, "; read", time.strftime("%Y-%m-%d %H:%M:%S %Z")); return {ft: reading(ft, lambda L: L.logV) for ft in FT}
def dry(ft, cause): return reading(ft, lambda L: true_logV(with_x(copy(L)), cause, ft) + np.random.default_rng(5).normal(0, .04, L.n)[L.dsc] + np.random.default_rng(6).normal(0, .03, len(L.r)))
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "check": check()
    elif a[0] == "pre": pre(a[1])
    elif a[0] == "sky": [sky(a[1], c, int(a[3]) if len(a) > 3 else 160) for c in a[2].split(",")]
    elif a[0] == "rand": rand(a[1])
    elif a[0] == "lines": report(a[1])
    elif a[0] == "seal": seal()
    elif a[0] == "dry": dry(a[1], a[2])                    # a made-up sky through the reading, to test the program
    elif a[0] == "read": json.dump(read(), open(os.path.join(HERE, "osw1b.json"), "w"), default=float)

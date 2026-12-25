"""SRT1, second program (blind): is the calm charge at the edge of gas-rich discs still short of rest?
Written from the rules page and the data stores alone. Own clocks, own unsettled rule in the fit, own made-up skies, own misfit, own lines.
Borrowed from OSW1's second program after checking: which rings are inner, 0.7 and last; the gas share (gas to stars against the usual one at that total mass);
the idea of the inner fit (one star factor, prior 0.25 dex, one speed level per disc summed out). No line of the first program of this lane was opened.
  check             clocks, derivatives, the fit against itself, what the rule does on paper (no measured speed beside the law)
  pre  F            sizes of error per disc from made-up skies, footing F
  cal  F            zero points and errors at every place X, from skies in which that X is true
  sky  F C,C [N]    N made-up skies of cause C, all X read
  lines F           lines and power (all 354 and every sample); written to srt1b_lines_F.json in the data folder
  dry  F C SEED     a made-up sky through the whole reading
  seal              sha256 of this file, RULES_B.md and the sky files
  read              the one reading of the real discs (refuses without a valid seal)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time, hashlib
sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_k] = "1"
import numpy as np; np.seterr(all="ignore")          # this Mac's matmul raises false alarms; results are tested for finite numbers
from scipy.special import iv, kv

HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(HERE, "..", "..", "..", "_external_data")
UNIT = 3.0856775814913673e13; A0 = dict(canonical=9.36e-11 * UNIT, alt=1.13e-10 * UNIT); FT = ("canonical", "alt")
G = 4.30091e-6; LN = math.log(10.0); KPC = 3.0856775814913673e21; MSUN = 1.98847e33; GYR = 3.15576e16
RATE = 0.139 * 500 * MSUN / KPC ** 2 * 200 * GYR / (KPC / 1e5)            # settling per Gyr for a density of 1 sun per kpc^3
TURN = KPC / 1e5 / GYR                                                    # Gyr in 1 kpc / (km/s)
AGE, DEPTH = 4.0, 0.58
XM = (1, 2, 3, 4, 5, 6, 7, 8.5, 10, 12, 14, 17, 20, 25, 30, 40, 60, 100); XT = (5, 10, 15, 20, 25, 30, 37, 45, 60, 80, 100, 150, 250)
PL = np.array([(0, 0.)] + [(0, x) for x in XM] + [(1, x) for x in XT] + [(0, np.inf)]); NP = len(PL)       # places: clock (0 MEET, 1 TURN), X; first = at rest, last = nothing has settled
def place(c, x): return int(np.where((PL[:, 0] == c) & (PL[:, 1] == x))[0][0])
def pname(i): return "at rest" if i == 0 else "nothing settled" if i == NP - 1 else ("MEET", "TURN")[int(PL[i, 0])] + f" {PL[i, 1]:g}"
NAMES = ("edge level", "edge gas", "edge mass", "edge clock", "0.7 level", "0.7 gas", "0.7 mass", "star level", "star gas", "star mass"); CL = 3
SAMP = ("ALL", "SPARC", "Ap+WAL", "old", "new", "M>9.5", "tilt 45-75", "no bulge", "last>=3 Rd")

# ---------- the law, and the law with charge that has not settled ----------
def law2(b, r, a): q = np.sqrt(b * b + 4 * a * r * b); return .5 * (b + q), .5 * (1 + (b + 2 * a * r) / q)      # V^2 and dV^2/db
def t_meet(b, r, a): return 4 * math.pi * G * r * r / (np.maximum(law2(b, r, a)[0] - b, 1e-6) * RATE)           # Gyr, density from the law
def speed2(b, r, a, pl, depth=DEPTH, creep="exp", dens=None):
    """V^2 of the unsettled rule and its derivative with b; pl = (clock, X) per column; dens = charge pull times r taken from elsewhere"""
    VL, dL = law2(b, r, a); P = VL - b; dP = dL - 1; iX = 1 / np.maximum(pl[:, 1], 1e-9); meet = pl[:, 0] == 0
    k = AGE * iX * np.where(meet, RATE / (4 * math.pi * G * r * r), 1 / (TURN * r)); s = P if dens is None else dens; v = np.sqrt(VL); u = k * np.where(meet, s, v); du = k * np.where(meet, dP if dens is None else 0., .5 * dL / v)
    u = np.minimum(u, 600.); E, dE = (np.exp(-u), -np.exp(-u) * du) if creep == "exp" else (1 / (1 + u), -du / (1 + u) ** 2)
    return VL - depth * P * E, dL - depth * (dP * E + P * dE)

# ---------- discs ----------
class T_: pass
def copy(L, **k): M = T_(); M.__dict__.update(L.__dict__); M.__dict__.update(k); return M
def total(ms, mg): return np.log10(10 ** ms + 10 ** mg)
def gas_share(ms, mg, ref=None): m = total(ms, mg); return mg - ms - np.polyval(np.polyfit(m - 10, mg - ms, 2) if ref is None else ref, m - 10)
def dress(L): L.m = total(L.ms, L.mg); L.x = gas_share(L.ms, L.mg); return L
def load(drop_last=False, images=False, small=False):
    d = dict(np.load(os.path.join(EXT, "rgo1_rings.npz"))); fb = np.load(os.path.join(EXT, "dsp1_layout.npz"))["fb"]; big = np.log10(10 ** d["ms"] + 10 ** d["mg"]) >= 9
    J = np.where((d["inc"] >= 30) & (d["inter"] == 0) & (~big if small else big))[0]; assert small or len(J) == 354
    L = T_(); L.n = len(J); L.name = d["name"][J]; [setattr(L, k, d[k][J].astype(float)) for k in ("ms", "mg", "Rd", "inc", "ei", "eD", "src", "new", "beam")]; L.fb = fb[J].copy(); st = d["st"].copy(); L.hasim = np.isfinite(d["Rdi"][J])
    if images: im = np.isfinite(d["sti"]); st[im] = d["sti"][im]; L.Rd = np.where(L.hasim, d["Rdi"][J], L.Rd)
    ins, who, mid, edge = [], [], [], []
    for q, j in enumerate(J):
        h = np.where(d["id"] == j)[0]; h = h[:-1] if drop_last else h; r = d["r"][h]; a = h[(r >= d["Rd"][j]) & (r <= .5 * r[-1])]; ins += list(a); who += [q] * len(a); mid.append(h[:-1][np.argmin(abs(r[:-1] / r[-1] - .7))]); edge.append(h[-1])
    h = np.array(ins + mid + edge); L.ni = len(ins); L.D = np.concatenate([who, np.arange(L.n), np.arange(L.n)]).astype(int); L.ring = h
    L.r, L.st, L.gs, L.shc, L.sha = d["r"][h], np.maximum(st[h], 1.), d["gs"][h], d["shc"][h], d["sha"][h]; L.er = np.minimum(d["eV"][h] / d["V"][h], .5) / LN; L.t = L.r / L.r[-L.n:][L.D]
    c = np.bincount(L.D[:L.ni], minlength=L.n); L.has = c > 0; L.who = np.where(L.has)[0]; L.start = np.concatenate([[0], np.cumsum(c[L.has])[:-1]]); L.pos = np.searchsorted(L.who, L.D[:L.ni])
    L.tilt = np.radians(L.ei) / np.tan(np.radians(np.minimum(L.inc, 89.))) / LN; L.shift = np.zeros(len(h)); return dress(L)
def measured(L): return np.log10(np.load(os.path.join(EXT, "rgo1_rings.npz"))["V"][L.ring])                   # called by read() only
def samples(L): return [np.ones(L.n, bool), L.src == 0, L.src > 0, L.new == 0, L.new == 1, L.m >= 9.5, (L.inc >= 45) & (L.inc <= 75), L.fb == 0, L.r[-L.n:] / L.Rd >= 3]

# ---------- each disc weighs its own stars by its inner rings, with the rule on them; then the rule forecasts ----------
def weigh(L, lv, a0, pl=PL, rule=None, own_curve=False):
    """edge miss, 0.7 miss (measured minus forecast, dex) and star factor (dex), (discs, places)"""
    rule = rule or {}; ni, n = L.ni, L.n; add = lambda q: np.add.reduceat(q, L.start, 0); y = lv - L.shift; r = L.r[:, None]; gs = L.gs[:, None]; st = L.st[:, None]; dens = None
    if own_curve:                                               # charge pull times r from this disc's own curve, never under a fifth of the law's, star factor of the law at rest
        f0 = weigh(L, lv, a0, PL[:1])[2]; b0 = np.maximum(st * 10 ** f0[L.D] + gs, 1.); dens = np.maximum(10 ** (2 * y[:, None]) - b0, .2 * (law2(b0, r, a0)[0] - b0))
    cut = lambda s: dict(rule, dens=None if dens is None else dens[s]); w = (1 / (L.er[:ni] ** 2 + .02 ** 2))[:, None]; share = 1 / (1 / (L.tilt[L.who] ** 2 + .03 ** 2)[:, None] + add(w)); f = np.zeros((len(L.who), len(pl))); I = slice(0, ni)
    for it in range(9):
        S = st[I] * 10 ** f[L.pos]; b = np.maximum(S + gs[I], 1.); V2, dV = speed2(b, r[I], a0, pl, **cut(I)); g = .5 * dV / V2 * S; e = y[I, None] - .5 * np.log10(V2)
        a1, a2 = add(w * g), add(w * e); A = add(w * g * g) - a1 * a1 * share + 16.; B = add(w * g * e) - a1 * a2 * share - 16. * f; s = np.clip(B / A, -.35, .35); f = f + s         # 16 = 1 / 0.25^2
        if abs(s).max() < 1e-4: break
    F = np.zeros((n, len(pl))); F[L.who] = f; out = []
    for h in (slice(ni + n, None), slice(ni, ni + n)): b = np.maximum(st[h] * 10 ** F + gs[h], 1.); out.append(y[h, None] - .5 * np.log10(speed2(b, r[h], a0, pl, **cut(h))[0]))
    return out[0], out[1], F
def clock(L, a0): e = slice(-L.n, None); return np.log10(t_meet(np.maximum(L.st + L.gs, 1.)[e], L.r[e], a0))    # log10 Gyr at the last ring: listed masses, law at rest, so no measured speed enters

def huber(X, s, Y, k=2.):                                       # straight fit that does not follow far-off discs; s = error per disc
    w = 1 / s ** 2; H = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T); B = H @ Y; c = (k * s)[:, None]
    for _ in range(6): m = X @ B; B = H @ (m + np.clip(Y - m, -c, c))
    return B
def ten(L, R, sg, ck, j):
    """ten numbers (10, places) from discs j; sg = sizes of error per disc (edge, 0.7, star)"""
    out = []
    for i in range(3):
        q = j if i < 2 else j[L.has[j]]; s = np.sqrt(sg[i][q] ** 2 + .03 ** 2); w = 1 / s ** 2; w = w / w.sum(); cen = lambda v: v[q] - w @ v[q]; X = np.stack([np.ones(len(q)), cen(L.x), cen(L.m)], 1); out.append(huber(X, s, R[i][q]))
        if i == 0: out.append(huber(np.column_stack([X, cen(ck)]), s, R[i][q])[3:])
    return np.concatenate(out)

# ---------- made-up skies ----------
SH = dict(star=.08, gas=.04, dist=.025, step=.05, tilt=.05, speed=.01, size=.04, puff=1., thin=.10)
#   shared by all discs: star mass, gas mass, distance (dex); star mass in step with gas share and with total mass (per factor ten); speeds; star sizes; random motion of the gas not put back (in units of 9 km/s worth); star mass in step with disc size at one mass (per factor ten)
OWN = dict(star=.15, gas=.08, size=.07, level=.025, warp=.035, ring=.02)                 # each disc its own; warp grows with (r/last)^2
MIX = dict(rate=.15, depth=.06)                                                           # unsettled discs do not all have one past: dex in X t, share in the depth
CAUSES = ("law", "field", "weak", "loss", "haloN", "haloC", "MEET4", "MEET7", "MEET12", "TURN30", "TURN60"); UNS = CAUSES[6:]; LOSS = .055; WEAK = -.15
def freeman(u): y = np.minimum(u, 80.) / 2; return 2 * y * y * (iv(0, y) * kv(0, y) - iv(1, y) * kv(1, y)) * np.maximum(u / 80., 1) ** -1
def nfw2(L, lM, lc):                                                                      # V^2 of an ordinary halo (200 times critical, H0 = 70)
    rho = 3 * .07 ** 2 / (8 * math.pi * G); R2 = (3 * 10 ** lM / (800 * math.pi * rho)) ** (1 / 3); c = 10 ** lc; mu = lambda y: np.log1p(y) - y / (1 + y); return G * 10 ** lM[L.D] * mu((c / R2)[L.D] * L.r) / mu(c)[L.D] / L.r
def halo_mass(ms): M = np.linspace(9.5, 15.5, 1500); q = 10 ** (M - 11.59); return np.interp(ms, M + np.log10(.0702 / (q ** -1.376 + q ** .608)), M)                       # Moster and others 2013
def conc(lM): return .905 - .101 * (lM + math.log10(.7) - 12)                             # Dutton and Maccio 2014
TUNE = {}
def haloC(L, ft, dM=0., dc=0.):                                                           # cored halo (Read and others 2016), masses set so that its edge speeds follow the law on average
    core = lambda: np.tanh(L.r / (1.75 * 1.678 * L.Rd)[L.D]); b = np.maximum(L.st + L.gs, 1.)
    if ft not in TUNE:
        from scipy.optimize import least_squares
        e = slice(-L.n, None); goal = .5 * np.log10(law2(b, L.r, A0[ft])[0])[e]
        def f(p): lM = halo_mass(L.ms) + p[0] + p[1] * (L.m - 10); return .5 * np.log10(b + nfw2(L, lM, conc(lM)) * core())[e] - goal
        TUNE[ft] = least_squares(f, [0., 0.], loss="soft_l1", f_scale=.05).x
    p = TUNE[ft]; lM = halo_mass(L.ms) + p[0] + p[1] * (L.m - 10) + dM; return b + nfw2(L, lM, conc(lM) + dc) * core()
def truth(L, cause, ft, rng=None, X=None, c=None):
    """true log10 speeds; X = (clock, X) row for an unsettled sky at that place; c = size of loss by gas share on top"""
    b = np.maximum(L.st + L.gs, 1.); a = A0[ft]; g = (lambda s: rng.normal(0, s, L.n)) if rng is not None else (lambda s: np.zeros(L.n))
    if cause in UNS: X = PL[place(0 if cause[0] == "M" else 1, float(cause[4:]))]
    if X is not None: q = np.column_stack([np.full(L.n, X[0]), X[1] * 10 ** g(MIX["rate"])])[L.D]; v = .5 * np.log10(speed2(b, L.r, a, q, depth=(DEPTH + g(MIX["depth"]))[L.D])[0])     # one place per ring here
    elif cause == "haloN": lM = halo_mass(L.ms) + g(.15); v = .5 * np.log10(b + nfw2(L, lM, conc(lM) + g(.11)))
    elif cause == "haloC": v = .5 * np.log10(haloC(L, ft, g(.15), g(.11)))
    else: v = .5 * np.log10(law2(b, L.r, a * 10 ** (WEAK if cause == "weak" else 0.))[0])
    if cause == "field": v = v + (L.shc if ft == "canonical" else L.sha)
    if cause == "loss" or c: v = v - (LOSS if c is None else c) * L.x[L.D] * L.t ** 2
    return v
def observe(L, lv, rng=None, s=None):
    """listed tables and speeds as a true sky would give them; s = shared errors"""
    z = dict.fromkeys(SH, 0.); z.update(s or {}); g = (lambda k: rng.normal(0, 1, k)) if rng is not None else np.zeros; n, D = L.n, L.D; big = np.log10(L.Rd); big = big - np.polyval(np.polyfit(L.m, big, 1), L.m)
    es = OWN["star"] * g(n) + z["star"] + z["step"] * L.x + z["tilt"] * (L.m - 10) + z["thin"] * big; eg = OWN["gas"] * g(n) + z["gas"]; ed = L.eD / LN * g(n) + z["dist"]; ez = OWN["size"] * g(n) + z["size"]; u = L.r / L.Rd[D]; fb = L.fb[D]
    O = copy(L, r=L.r * 10 ** ed[D], Rd=L.Rd * 10 ** (ed + ez), ms=L.ms + 2 * ed + es, mg=L.mg + 2 * ed + eg, gs=L.gs * 10 ** (ed + eg)[D], st=L.st * 10 ** (ed + es)[D] * (fb + (1 - fb) * freeman(u * 10 ** -ez[D]) * 10 ** -ez[D] / freeman(u)))
    i2 = np.radians(np.clip(L.inc + L.ei * g(n), 15, 165)); lev = np.log10(np.sin(np.radians(L.inc)) / np.sin(i2)) + OWN["level"] * g(n) + z["speed"]; lv = .5 * np.log10(np.maximum(10 ** (2 * lv) - z["puff"] * 81. * 3.3 * L.t, .5 * 10 ** (2 * lv)))
    return dress(O), lv + lev[D] + OWN["warp"] * g(n)[D] * L.t ** 2 + np.sqrt(L.er ** 2 + (OWN["ring"] if rng is not None else 0.) ** 2) * g(len(lv))
def shared(rng): return {k: rng.normal(0, v) for k, v in SH.items()}
def rngs(ft, kind, i): return [np.random.default_rng([25122026, FT.index(ft), kind, i, k]) for k in range(3)]    # past of the discs, their own errors, shared errors
F_ = lambda what, ft, c="": os.path.join(EXT, f"srt1b_{what}_{ft}{'_' + c if c else ''}.npz")

def pre(ft, N=200):
    L = load(); R = [[], [], []]; lv = truth(L, "law", ft)
    for i in range(N): O, v = observe(L, lv, rngs(ft, 1, i)[1]); [R[q].append(y[:, 0]) for q, y in enumerate(weigh(O, v, A0[ft], PL[:1]))]
    sg = np.array([.5 * np.subtract(*np.percentile(np.array(r), (84.13, 15.87), axis=0)) for r in R]); np.savez(F_("pre", ft), sg=sg); print(ft, "error per disc, 16/50/84 per cent, dex: edge, 0.7 ring, star factor", [np.round(np.percentile(s[L.has], (16, 50, 84)), 3).tolist() for s in sg])
def cal(ft, N=400, NL=100):
    """at every place: skies with that X true (same dice at every place), read at that X; also the same with a loss by gas share on top; also the law with no shared errors"""
    L = load(); sg = np.load(F_("pre", ft))["sg"]; J = [np.where(m)[0] for m in samples(L)]; Z = np.zeros((N, len(J), 10, NP), np.float32); W = np.zeros((NL, len(J), 10, NP), np.float32); Q = np.zeros((N, len(J), 10), np.float32); t = time.time()
    for i in range(N):
        s = shared(rngs(ft, 2, i)[2])
        for p in range(NP):
            for c in ((0., LOSS) if i < NL else (0.,)):
                a, b, _ = rngs(ft, 2, i); O, v = observe(L, truth(L, "law", ft, a, X=PL[p] if p else None, c=c), b, s); R = weigh(O, v, A0[ft], PL[p:p + 1]); ck = clock(O, A0[ft]); n = np.array([ten(O, R, sg, ck, j)[:, 0] for j in J])
                if c: W[i, :, :, p] = n - Z[i, :, :, p]
                else: Z[i, :, :, p] = n
        O, v = observe(L, truth(L, "law", ft), rngs(ft, 2, i)[1]); R = weigh(O, v, A0[ft], PL[:1]); ck = clock(O, A0[ft]); Q[i] = [ten(O, R, sg, ck, j)[:, 0] for j in J]
        if i % 50 == 0: print(ft, "cal", i, round(time.time() - t), "s", flush=True)
    assert np.isfinite(Z).all() and np.isfinite(W).all(); np.savez(F_("cal", ft), Z=Z, W=W / LOSS, Q=Q)
def sky(ft, cause, N=240):
    L = load(); sg = np.load(F_("pre", ft))["sg"]; J = [np.where(m)[0] for m in samples(L)]; out = np.zeros((N, len(J), 10, NP), np.float32); t = time.time()
    for i in range(N): a, b, c = rngs(ft, 10 + CAUSES.index(cause), i); O, v = observe(L, truth(L, cause, ft, a), b, shared(c)); R = weigh(O, v, A0[ft]); ck = clock(O, A0[ft]); out[i] = [ten(O, R, sg, ck, j) for j in J]
    assert np.isfinite(out).all(); np.savez(F_("sky", ft, cause), n=out); print(ft, cause, N, "skies", round((time.time() - t) / N, 2), "s each", flush=True)

# ---------- misfit ----------
ALL10 = np.arange(10)
def ruler(C, q, extra=None, use=ALL10):
    """zero points, errors, what a loss by gas share does, at every place, for sample q; extra = more scatter than the skies had"""
    Z = C["Z"][:, q].astype(float); N = len(Z); z = Z.mean(0); cov = np.array([np.cov(Z[:, :, p].T) for p in range(NP)]); k = 1. if extra is None else 0.
    cov = cov + (0. if extra is None else extra); W = [np.linalg.cholesky(np.linalg.inv(c[np.ix_(use, use)]) * (N - len(use) - 2) / (N - 1)).T for c in cov]
    return dict(z=z, cov=cov, sd=np.sqrt(np.array([np.diag(c) for c in cov])).T, W=np.array(W), tau=C["W"][:, q].astype(float).mean(0), use=use)
def judge(n, K):
    """n (10, places). C over every X and both clocks; G = law at rest and a loss by gas share of free size; none = law at rest; H = both together at each place"""
    u = K["use"]; d = n - K["z"]; e = np.einsum("pab,bp->pa", K["W"], d[u]); t = np.einsum("pab,bp->pa", K["W"], K["tau"][u]); C = (e ** 2).sum(1); c = (e * t).sum(1) / (t ** 2).sum(1); H = C - c * c * (t ** 2).sum(1)
    im = int(np.argmin(C)); o = dict(C=float(C[im]), at=im, G=float(H[0]), loss=float(c[0]), none=float(C[0]), trend=float(d[1, 0] / K["sd"][1, 0]), clock=float(d[CL, 0] / K["sd"][CL, 0])); m, t_ = PL[:, 0] == 0, PL[:, 0] == 1; o["meet"] = float(C[m].min()); o["meet_at"] = int(np.where(m)[0][np.argmin(C[m])]); o["turn"] = float(min(C[t_].min(), C[0])); o["turn_at"] = int(np.where(t_)[0][np.argmin(C[t_])]); o["curve"] = C; o["H"] = H; o["loss_at"] = c; o["d"] = d; return o
def word(o, hi, lo):
    if o["trend"] > -2: return "NO TREND"
    if o["C"] > hi and o["C"] > o["G"]: return "DO NOT"
    if o["C"] < lo and o["C"] < o["G"] and o["none"] - o["C"] >= 9: return "DO IT"
    return "CANNOT TELL"
RIV = ("law", "field", "weak", "loss", "haloN", "haloC"); RISK = .025
def set_lines(J):
    """DO NOT above hi (and C > G): hi leaves every unsettled cause 2.5 per cent of its skies above it, the least favourable cause counts;
    DO IT below lo (and C < G, and 9 better than none): the largest lo, not above hi, at which no rival is told DO IT in more than 2.5 per cent of its skies"""
    hi = lo = max(np.percentile([o["C"] for o in J[c]], 100 * (1 - RISK)) for c in UNS)
    for c in RIV:
        v = sorted(o["C"] for o in J[c] if o["trend"] <= -2 and o["C"] < o["G"] and o["none"] - o["C"] >= 9); k = int(RISK * len(J[c]))
        if len(v) > k: lo = min(lo, v[k])
    return float(hi), float(lo)
WORDS = ("DO IT", "DO NOT", "CANNOT TELL", "NO TREND")
def skies(ft): return {c: np.load(F_("sky", ft, c))["n"] for c in CAUSES}
def lines(C, S, q, extra=None, use=ALL10, seed=0):
    K = ruler(C, q, extra, use); rng = np.random.default_rng([77, q, seed]); root = 0.
    if extra is not None: w, U = np.linalg.eigh(extra); root = U * np.sqrt(np.maximum(w, 0))
    J = {c: [judge(n + (0. if extra is None else (root @ rng.normal(size=10))[:, None]), K) for n in S[c][:, q].astype(float)] for c in CAUSES}; hi, lo = set_lines(J)
    return K, dict(hi=hi, lo=lo, power={c: {w: round(float(np.mean([word(o, hi, lo) == w for o in J[c]])), 3) for w in WORDS} for c in CAUSES}, med={c: [round(float(np.median([o[k] for o in J[c]])), 1) for k in ("C", "G", "none")] for c in CAUSES}), J
def show_lines(ln, P=print):
    P(f"  DO NOT if C > {ln['hi']:.1f} and C > G; DO IT if C < {ln['lo']:.1f}, C < G and none - C >= 9")
    for c in CAUSES: P(f"    true {c:<7} middle C {ln['med'][c][0]:6.1f}  G {ln['med'][c][1]:6.1f}  none {ln['med'][c][2]:6.1f} | " + "  ".join(f"{w} {100 * p:5.1f} %" for w, p in ln["power"][c].items()))
def row(v, f="{:11.4f}"): return "".join(f.format(x) for x in v)
def report(ft):
    C = np.load(F_("cal", ft)); C = {k: C[k] for k in C.files}; S = skies(ft); res = {}
    for q, tag in enumerate(SAMP):
        K, ln, J = lines(C, S, q); res[tag] = dict(hi=ln["hi"], lo=ln["lo"], power=ln["power"]); print(f"\n== {ft}, {tag} ==")
        if q == 0:
            print("  number              " + "".join(f"{n:>11}" for n in NAMES)); print("  zero, law at rest   " + row(K["z"][:, 0])); print("  zero, MEET 7 true   " + row(K["z"][:, place(0, 7)])); print("  error, law at rest  " + row(K["sd"][:, 0])); print("  error, MEET 7 true  " + row(K["sd"][:, place(0, 7)])); print("  of it own errors    " + row(C["Q"][:, 0].std(0))); print("  loss of 0.055 does  " + row(K["tau"][:, 0] * .055)); print("  middle of the skies, law at rest, less zero, dex")
            for c in CAUSES: print(f"    true {c:<7}      " + row(np.median(S[c][:, 0, :, 0], 0) - K["z"][:, 0]))
            print("  best place in true skies, 16/50/84:", {c: [pname(int(np.percentile([o["meet_at"] for o in J[c]], p, method="nearest"))) for p in (16, 50, 84)] for c in UNS})
        show_lines(ln)
    json.dump(res, open(F_("lines", ft).replace(".npz", ".json"), "w"), indent=1)

# ---------- checks without any measured speed ----------
def check():
    P = print; L = load(); e = slice(-L.n, None); q = np.argsort(L.x); lo3, hi3 = q[:118], q[-118:]; P("discs", L.n, "inner rings", L.ni, "discs without", int((~L.has).sum()), "| samples", dict(zip(SAMP, [int(m.sum()) for m in samples(L)])))
    for ft in FT:
        a = A0[ft]; b = np.maximum(L.st + L.gs, 1.); t = 10 ** clock(L, a); tt = TURN * L.r[e] / np.sqrt(law2(b, L.r, a)[0])[e]
        P(f"\n{ft}: MEET settling time at the last ring, Gyr, 2.5/50/97.5 per cent", np.round(np.percentile(t, (2.5, 50, 97.5)), 2), "gas-poor / gas-rich third", np.round([np.median(t[lo3]), np.median(t[hi3])], 2), "| TURN", np.round(np.percentile(tt, (2.5, 50, 97.5)), 3), "| the two clocks agree disc by disc, r =", round(float(np.corrcoef(np.log(t), np.log(tt))[0, 1]), 3))
        h = 1e-4; v = [np.log(speed2(b[:, None] * math.exp(s), L.r[:, None], a, PL)[0]) for s in (h, -h)]; V2, dV = speed2(b[:, None], L.r[:, None], a, PL); P("  derivative against small steps, largest difference", f"{abs((v[0] - v[1]) / 2 / h - dV / V2 * b[:, None]).max():.1e}")
        big = 0.
        for p in range(NP): R = weigh(L, truth(L, "law", ft, X=PL[p]) if p else truth(L, "law", ft), a, PL[p:p + 1]); big = max(big, max(abs(x).max() for x in R))
        P("  every X true, no errors, read at the same X: largest miss", f"{big:.1e}")
        rng = np.random.default_rng(3); O, v = observe(L, truth(L, "MEET12", ft, rng), rng, shared(rng)); f = weigh(O, v, a)[2]; fs = np.arange(-1.2, 1.2001, .001); worst = 0.       # the fit against a plain scan of its own sum of squares
        for d in rng.choice(L.who, 40, replace=False):
            h = np.where(O.D[:O.ni] == d)[0]; w = 1 / (O.er[h] ** 2 + .02 ** 2)
            for p in (0, place(0, 12), place(1, 60), NP - 1):
                e_ = v[h, None] - .5 * np.log10(speed2(np.maximum(O.st[h, None] * 10 ** fs + O.gs[h, None], 1.), O.r[h, None], a, PL[p:p + 1])[0]); M = (w[:, None] * e_ ** 2).sum(0) - (w[:, None] * e_).sum(0) ** 2 / (1 / (O.tilt[d] ** 2 + .03 ** 2) + w.sum()) + 16 * fs ** 2; at = lambda x: np.interp(x, fs, M); worst = max(worst, float(at(f[d, p]) - M.min()))
        P("  star factor against a plain scan, 40 discs, four X: worst sum of squares above the scan's lowest", f"{worst:.1e}")
        sg = np.full((3, L.n), .06); ck = clock(L, a); J = np.arange(L.n)
        for c in UNS + ("loss", "haloN", "haloC", "field"):
            R = weigh(L, truth(L, c, ft), a, PL[:1]); n = ten(L, R, sg, ck, J)[:, 0]; P(f"  on paper, no errors, true {c:<7} read by the law at rest: gas-poor third {np.median(R[0][lo3]):+.3f}, gas-rich {np.median(R[0][hi3]):+.3f};" + "".join(f" {k} {x:+.3f}" for k, x in zip(NAMES, n)))
        O = weigh(L, truth(L, "MEET7", ft), a, PL, own_curve=True); P("  density from each disc's own curve, MEET 7 true: middle size of edge miss at X = 7", f"{np.median(abs(O[0][:, place(0, 7)])):.4f}", "at rest", f"{np.median(abs(O[0][:, 0])):.4f}")
        P("  cored halo: halo mass moved by (dex; per factor ten)", np.round(haloC(L, ft) is not None and TUNE[ft], 3))

# ---------- the reading ----------
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
def files(): return [F_(w, f) for f in FT for w in ("pre", "cal")] + [F_("sky", f, c) for f in FT for c in CAUSES]
def seal():
    p = os.path.join(HERE, "SEAL.json"); assert not os.path.exists(p), "sealed already"; json.dump(dict(time=time.strftime("%Y-%m-%d %H:%M:%S %Z"), **{k: sha(os.path.join(HERE, k)) for k in ("srt1b.py", "RULES_B.md")}, skies={os.path.basename(f): sha(f) for f in files()}), open(p, "w"), indent=1); print("sealed")
def sealed():
    q = json.load(open(os.path.join(HERE, "SEAL.json"))); assert all(q[k] == sha(os.path.join(HERE, k)) for k in ("srt1b.py", "RULES_B.md")) and all(q["skies"][os.path.basename(f)] == sha(f) for f in files()), "seal broken"; return q["time"]
def scatter(L, R, sg, ck, j, rng, N=400): return np.cov(np.array([ten(L, R, sg, ck, rng.choice(j, len(j)))[:, 0] for _ in range(N)]).T)       # discs drawn again and again
def changed(ft, L):
    s = 10 ** .15; a = A0[ft]; std = {}; I = load(images=True)
    return {"full field equation": (copy(L, shift=L.shc if ft == "canonical" else L.sha), a, std), "last ring out": (load(drop_last=True), a, std), "stars 0.15 heavier": (dress(copy(L, ms=L.ms + .15, st=L.st * s)), a, std), "stars 0.15 lighter": (dress(copy(L, ms=L.ms - .15, st=L.st / s)), a, std), "gas 0.15 heavier": (dress(copy(L, mg=L.mg + .15, gs=L.gs * s)), a, std), "star discs from images": (I, a, std), "a0 0.1 higher": (L, a * 10 ** .1, std), "a0 0.1 lower": (L, a / 10 ** .1, std),
            "shallower loss 0.47": (L, a, dict(rule=dict(depth=.47))), "deeper loss 0.67": (L, a, dict(rule=dict(depth=.67))), "slower creep to rest": (L, a, dict(rule=dict(creep="slow"))), "density from own curve": (L, a, dict(own_curve=True))}
def reading(ft, speeds, P=print):
    L = load(); C = np.load(F_("cal", ft)); C = {k: C[k] for k in C.files}; S = skies(ft); sg = np.load(F_("pre", ft))["sg"]; a = A0[ft]; lv = speeds(L); R = weigh(L, lv, a); R0 = [x[:, :1] for x in R]; ck = clock(L, a); rng = np.random.default_rng([99, FT.index(ft)]); res = {}; P(f"\n==== {ft} ====")
    def tell(tag, n, K, hi, lo):
        o = judge(n, K); w = word(o, hi, lo); w2 = word(dict(o, trend=-9), hi, lo); P(f"  {tag:<23}{w:<12} (trend rule aside: {w2:<11}) C {o['C']:6.1f} at {pname(o['at']):<9} (MEET {o['meet']:6.1f} at {PL[o['meet_at'], 1]:g}; TURN {o['turn']:6.1f} at {PL[o['turn_at'], 1]:g}) G {o['G']:6.1f} (loss {o['loss']:+.3f}) none {o['none']:6.1f} | DO NOT over {hi:.1f}, DO IT under {lo:.1f} | gas trend {o['d'][1, 0]:+.4f} ({o['trend']:+.1f} errors), clock {o['d'][CL, 0]:+.4f} ({o['clock']:+.1f})")
        res[tag] = {k: o[k] for k in ("C", "G", "loss", "none", "trend", "clock", "meet", "turn")}; res[tag].update(word=w, word_trend_aside=w2, at=pname(o["at"]), meet_at=pname(o["meet_at"]), turn_at=pname(o["turn_at"]), hi=hi, lo=lo); return o
    for q, tag in enumerate(SAMP):
        j = np.where(samples(L)[q])[0]; n = ten(L, R, sg, ck, j); B = scatter(L, R0, sg, ck, j, rng); Cr = np.cov(C["Q"][:, q].T); up = np.maximum(1, np.sqrt(np.diag(B) / np.diag(Cr))); extra = Cr * np.outer(up, up) - Cr; K, ln, _ = lines(C, S, q, extra); o = tell(tag, n, K, ln["hi"], ln["lo"]); res[tag]["discs"] = len(j)
        if q == 0:
            K0, ln0 = K, ln; P("    number, law at rest " + "".join(f"{v:>11}" for v in NAMES)); [P(f"    {k:<20}" + row(v)) for k, v in (("measured", n[:, 0]), ("zero", K["z"][:, 0]), ("less zero", o["d"][:, 0]), ("error", K["sd"][:, 0]))]; P("    in errors           " + row(o["d"][:, 0] / K["sd"][:, 0], "{:11.1f}")); P("    real scatter / skies" + row(np.sqrt(np.diag(B) / np.diag(Cr)), "{:11.2f}"))
            for p in sorted({o["meet_at"], o["turn_at"], place(0, 7), place(1, 30)}): P(f"    left at {pname(p):<12}" + row(o["d"][:, p])); P("       in errors        " + row(o["d"][:, p] / K["sd"][:, p], "{:11.1f}"))
            P("    C by X: " + "  ".join(f"{pname(p)} {o['curve'][p]:.1f}" for p in range(NP))); P("    with a free loss by gas share as well: " + "  ".join(f"{pname(p)} {o['H'][p]:.1f}" for p in range(NP))); P("  lines and power with these errors"); show_lines(ln, P)
            res["numbers"] = dict(names=NAMES, measured=n[:, 0].tolist(), zero=K["z"][:, 0].tolist(), less_zero=o["d"][:, 0].tolist(), error=K["sd"][:, 0].tolist(), scatter=np.sqrt(np.diag(B) / np.diag(Cr)).tolist()); res["power"] = ln["power"]
    for tag, (M, a_, kw) in changed(ft, L).items(): v = lv if M.ring is L.ring else speeds(M); tell(tag, ten(M, weigh(M, v, a_, **kw), sg, clock(M, a_), np.arange(M.n)), K0, ln0["hi"], ln0["lo"])
    w0 = res["ALL"]["word"]; dif = {k: v["word"] for k, v in res.items() if isinstance(v, dict) and "word" in v and v["word"] != w0}; sharp = {k: w for k, w in dif.items() if w in ("DO IT", "DO NOT")}
    P(f"  >>> {ft}: {w0}; rows with another word: {dif or 'none'}" + (" -> FRAGILE" if w0 in ("DO IT", "DO NOT") and sharp else "")); res["verdict"] = dict(word=w0, rows=dif, fragile=bool(w0 in ("DO IT", "DO NOT") and sharp)); return res
def read():
    t = sealed(); p = os.path.join(HERE, "srt1b.json"); assert not os.path.exists(p), "read already"; print("sealed", t, "; read", time.strftime("%Y-%m-%d %H:%M:%S %Z")); r = {ft: reading(ft, measured) for ft in FT}; json.dump(r, open(p, "w"), default=float)
    print("\nInformation only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
def dry(ft, cause, s): a, b, c = [np.random.default_rng([4242, s, k]) for k in range(3)]; O = {}; return reading(ft, lambda L: truth(L, cause, ft) + b.normal(0, .035, L.n)[L.D] + np.random.default_rng(6).normal(0, .03, len(L.r)))
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "check": check()
    elif a[0] == "pre": pre(a[1])
    elif a[0] == "cal": cal(a[1])
    elif a[0] == "sky": [sky(a[1], c, int(a[3]) if len(a) > 3 else 240) for c in (CAUSES if a[2] == "all" else a[2].split(","))]
    elif a[0] == "lines": report(a[1])
    elif a[0] == "dry": dry(a[1], a[2], int(a[3]))
    elif a[0] == "seal": seal()
    elif a[0] == "read": read()

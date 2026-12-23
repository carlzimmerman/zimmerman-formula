"""OPR8B step 3: simulated pairs from the raw catalogue, the replay with the push, forecasts p. Own program; definitions from MGP1 (sections 3 to 5, D1, D2, A2) and WGH1.
python3 -B fall_replay.py pairs | run <footing> <part i> <parts n> [sabotage]   -> scratch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, os, math, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np
from scipy.special import erf; from scipy.spatial import cKDTree
SC = os.environ["OPR8B_SCRATCH"]; REPO = os.path.dirname(os.path.dirname(HERE)); X = REPO + "/_external_data"; G = 4.30091727e-6; KPC = 3.0856775814913673e19; A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}   # kpc, km/s, Msun
GYR = 3.15576e16 / (KPC / 1e3); LAM = .7 * .07 ** 2; EDG = np.array([50., 100., 200., 350., 500.]); a_, h_ = .842842, .678; KB = 1e3 * a_ / h_; HZ = 100 * h_ * math.sqrt(.307 / a_ ** 3 + .693) / 1e3; BOX = 250.
# ---------------------------------------------------------------- simulated pairs
def dcom(z): x = np.linspace(0, .3, 3001); e = 1 / np.sqrt(.3 * (1 + x) ** 3 + .7); return np.interp(z, x, np.r_[0, np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(x))]) * 299792.458 / 70
def build():
    from astropy.io import fits
    D = fits.open(X + "/mss1/shadow/repo/_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits", memmap=True)[1].data; z, lm = np.array(D["Z"], float), np.array(D["LOGMSTAR"], float); fl = np.array(D["Z_ASSIGNED_FLAG"]).astype(int); ms = (fl == 0) | (fl == -1)
    dt = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("updist", "f4"), ("pos", "f4", 6), ("x", "f4", 3), ("m", "f4"), ("v", "f4"), ("r", "f4"), ("y", "f4", 5), ("sm", "f4"), ("icl", "f4"), ("sfr", "f4"), ("obs_sm", "f4"), ("obs_sfr", "f4"), ("obs_uv", "f4"), ("empty", "f4")]); m = np.memmap(X + "/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", dt, "r"); g = []
    for i in range(0, len(m), 1000000): c = m[i:i + 1000000]; g.append(np.array(c[((c["flags"] & 16) == 0) & (c["obs_sm"] > 10 ** 9.5)]))
    g = np.concatenate(g); xs = np.log10(g["obs_sm"].astype(float)); srt = np.sort(xs)[::-1]; Vs = (BOX / h_) ** 3; new = []
    for z1, z2, lo in ((.02, .09, 9.5), (.09, .15, 10.)):                                      # star masses by number per volume, WFI2's rule with area 2,680
        V = (dcom(z2) ** 3 - dcom(z1) ** 3) * 4 * np.pi / 3 * 2680 / 41253; k = (z > z1) & (z < z2); a, b = np.sort(lm[k]), np.sort(lm[k & ms]); t = np.arange(lo - .1, 11.76, .05); na, nb = len(a) - np.searchsorted(a, t, side="right"), len(b) - np.searchsorted(b, t, side="right"); q = np.interp(np.sqrt(na * nb / .804) / V * Vs, np.arange(1, len(srt) + 1), srt); new.append(np.interp(xs, q, t) + np.minimum(xs - q[0], 0) + np.maximum(xs - q[-1], 0))
    lg = .5 * (new[0] + new[1]); k = lg > 9.95; g, lg = g[k], lg[k]; Pm = np.mod(g["pos"][:, :3].astype(float), BOX); H = np.flatnonzero((lg >= 10.6) & (lg < 11.4)); T = cKDTree(Pm[H], boxsize=BOX); d, j = T.query(Pm[H], k=12, distance_upper_bound=4000 / KB); nn = np.full(len(H), -1)
    for i in range(len(H)):
        for c in range(1, 12):
            if j[i, c] < len(H) and abs(lg[H[i]] - lg[H[j[i, c]]]) <= .5: nn[i] = j[i, c]; break
    i = np.flatnonzero(nn >= 0); i = i[(nn[nn[i]] == i) & (i < nn[i])]; A, B = H[i], H[nn[i]]; S = np.flatnonzero(lg > 10.2); TS = cKDTree(Pm[S], boxsize=BOX); lo = np.minimum(lg[A], lg[B]) - .4; ok = np.ones(len(A), bool)
    for x in (A, B):
        for t, q in enumerate(TS.query_ball_point(Pm[x], 1000 / KB)): q = S[q]; ok[t] &= not np.any(lg[q[(q != A[t]) & (q != B[t])]] > lo[t])
    n0 = len(A); A, B = A[ok], B[ok]; r = Pm[B] - Pm[A]; r = (r - BOX * np.round(r / BOX)) * KB; v = (g["pos"][B, 3:] - g["pos"][A, 3:]).astype(float) + HZ * r
    np.savez(SC + "/pairs.npz", r=r, v=v, l1=lg[A], l2=lg[B], M1=g["m"][A] / h_, M2=g["m"][B] / h_, Rv1=g["r"][A] * a_ / h_, Rv2=g["r"][B] * a_ / h_); print("mutual pairs", n0, "lone", len(A), "median log halo mass", np.median(np.log10(np.r_[g["m"][A], g["m"][B]] / h_)))
# ---------------------------------------------------------------- the push
def m6(b, a0): R = 52.7 * (b / 1e10) ** (1 / 3); n = G * b / R ** 2 / a0; return (n / 2 + np.sqrt(n * n / 4 + n)) / n - 1
class Table:
    def __init__(s, th): z = np.load(f"{SC}/table_{th:g}.npz"); s.z = {k: z[k] for k in z.files}; n = int(np.argmax(s.z["Q"])) + 1; s.lm, s.lQm = s.z["lm"], np.log(np.maximum(s.z["Q"], 1e-300)); lq = np.linspace(-20, 1.5, 1500); s.q0, s.dq = lq[0], lq[1] - lq[0]; s.la = np.interp(lq, s.z["lnQ"], s.z["lnA"] - s.z["lnQ"]); s.LQ, s.lD = s.z["LQ"], s.z["lD"]
    def mterm(s, m): return np.exp(np.interp(np.log(m), s.lm, s.lQm)) / m                    # the term's own largest held charge over the ordinary mass
    def amp(s, Q): x = np.clip((np.log(np.maximum(Q, 1e-9)) - s.q0) / s.dq, 0, 1498.999); i = x.astype(int); return np.exp(s.la[i] + (x - i) * (s.la[i + 1] - s.la[i]))
    def C(s, Q, D, lit=False):
        T = s.z["Clit" if lit else "C"]; l = np.log(np.maximum(Q, 1e-12)); x = np.clip(np.interp(np.log(D), s.lD, np.arange(len(s.lD))), 0, len(s.lD) - 1.000001); i = x.astype(int); w = x - i; o = 0.
        for k, f in ((i, 1 - w), (i + 1, w)): y = np.clip((l - s.LQ[k, 0]) / (s.LQ[k, -1] - s.LQ[k, 0]) * (s.LQ.shape[1] - 1), 0, s.LQ.shape[1] - 1.000001); j = y.astype(int); o = o + f * (T[k, j] + (y - j) * (T[k, j + 1] - T[k, j]))
        return o
nf = lambda c: np.log1p(c) - c / (1 + c)
def light(M, Rv, d): return M * nf(9 * np.minimum(d / Rv, 6.)) / nf(9.)                       # light's halo inside d, concentration 9
class Push:
    """attraction over G/d^2 in Msun. mode: 'key' (this lane), 'const' (WGH1: amp = C = 1, rule 6), 'none', 'inf6' (rule 6's halos, soft only where they touch). over: what overlapping halos do: 'cut', 'zero', 'full', 'plan' (R2 as planned), 'keep' (charge kept)"""
    def __init__(s, T, foot, mu, th=None, mode="key", held=None, over="cut", sign=1., al=1.):
        s.a0, s.k, s.mode, s.over, s.sign, s.held = A0[foot], (mu or 0) / 1e3, mode, over, sign, held; s.b = [1.3 * 10 ** T[x] for x in ("l1", "l2")]; s.M = [T["M1"] * al, T["M2"] * al]; s.Rv = [T["Rv1"] * al ** (1 / 3), T["Rv2"] * al ** (1 / 3)]; s.top = [m6(b, s.a0) for b in s.b]; s.R6 = [np.sqrt(G * b * m * (1 + m) / s.a0) for b, m in zip(s.b, s.top)]
        if mode == "key": s.T = Table(th); s.top = [np.minimum(m, s.T.mterm(G * b * s.k ** 2 / s.a0)) for b, m in zip(s.b, s.top)]
    def __call__(s, d, on):
        M = [np.maximum(light(m, r, d), b) for m, r, b in zip(s.M, s.Rv, s.b)]
        return M[0] + M[1] - (s.push(d, [m - b for m, b in zip(M, s.b)]) if on and s.mode != "none" else 0.)
    def push(s, d, Q):
        """the push over G/d^2, from light's halos Q inside d"""
        m = [np.full(len(d), float(s.held)) if s.held is not None else np.minimum(s.top[i], d * np.sqrt(s.a0 / (G * np.maximum(Q[1 - i], 1e6)))) for i in (0, 1)]; q = [x / (1 + x) for x in m]; D = s.k * d; h = (1 + D) * np.exp(-D); full = Q[0] * q[1] + Q[1] * q[0]
        if s.mode == "const": return s.sign * h * full
        R = [np.sqrt(G * b * x * (1 + x) / s.a0) for b, x in zip(s.b, m)]
        if s.mode == "inf6": return s.sign * np.where(d < R[0] + R[1], full, 0.)
        m = [np.maximum(x, 1e-9) for x in m]; H = [x * b for x, b in zip(m, s.b)]; k2 = G * s.k ** 2 / s.a0; A = [s.T.amp(k2 * x) for x in H]
        if s.over in ("plan", "keep"): C = s.T.C(k2 * np.sqrt(H[0] * H[1]), D, s.over == "plan")
        else:                                                                                  # each halo cut at d/2: the law's charge inside d/2 is m b with m(1 + m) = a0 (d/2)^2/(G b)
            c = [np.minimum(x, np.sqrt(.25 + s.a0 * (d / 2) ** 2 / (G * b)) - .5) * b for x, b in zip(m, s.b)]; C = s.T.C(k2 * np.sqrt(c[0] * c[1]), D) * (c[0] * s.T.amp(k2 * c[0]) * c[1] * s.T.amp(k2 * c[1])) / (H[0] * A[0] * H[1] * A[1])
        src = [np.minimum(H[i], Q[i]) * A[i] + Q[i] - np.minimum(H[i], Q[i]) for i in (0, 1)]; push = h * C * (src[0] * q[1] * A[1] + src[1] * q[0] * A[0])
        if s.over in ("zero", "full"): push = np.where(d < R[0] + R[1], 0. if s.over == "zero" else full, push)
        return s.sign * push
def replay(r, v, F, t=3.8, ton=0., dt=.004, back=False):
    """drift, kick, drift (the source kicks first); softening 5 kpc"""
    r, v = r.copy(), v.copy(); n = int(round(t / dt)); h = t / n * GYR * (-1 if back else 1)
    for i in range(n): r += .5 * h * v; d = np.sqrt((r * r).sum(1)); v += h * r * (LAM - G * F(d, (i + .5) * t / n > ton) / (d * d + 25.) / d)[:, None]; r += .5 * h * v
    return r, v
# ---------------------------------------------------------------- speeds per ring: a Gaussian and a flat floor
def width(x, F, n=300):
    """most likely width of the Gaussian (cut at the window F) beside a floor of free share, by expectation steps with a doubled stride"""
    x2 = x * x; fl = .5 / F
    def step(s, f): g = np.exp(-x2 / (2 * s * s)) / (math.sqrt(2 * np.pi) * s * erf(F / s / math.sqrt(2))); a = (1 - f) * g; p = a / (a + f * fl); return math.sqrt((p * x2).sum() / p.sum()), min(max(1 - p.mean(), 1e-6), .9)
    s, f = 1.4826 * np.median(np.abs(x)), .03
    for _ in range(n):
        s1, f1 = step(s, f); e = abs(s1 / s - 1) + abs(f1 - f); s, f = max(s + 1.7 * (s1 - s), .2 * s), min(max(f + 1.7 * (f1 - f), 1e-6), .9)
        if e < 2e-5: break
    return s
def forecast(T, r, v, seeds):
    """widths [draw, ring]; six random directions a draw, 15 km/s of noise"""
    mt = np.log10(10 ** T["l1"] + 10 ** T["l2"]); V = 100 * 10 ** ((mt - 11.3) / 3); r2 = (r * r).sum(1); o = []
    for sd in seeds:
        g = np.random.default_rng(7000 + sd); R, y, W = [], [], []
        for _ in range(6): u = g.normal(size=r.shape); u /= np.sqrt((u * u).sum(1))[:, None]; z = (r * u).sum(1); vz = (v * u).sum(1) + g.normal(0, 15, len(z)); q = np.sqrt(np.maximum(r2 - z * z, 0)); k = (q >= 50) & (q < 500) & (np.abs(vz) < 1000); R.append(q[k]); y.append(vz[k] / V[k]); W.append(1000 / V[k])
        R, y, W = map(np.concatenate, (R, y, W)); b = np.digitize(R, EDG) - 1; o.append([width(y[b == i], W[b == i]) for i in range(4)])
    return o
MU = (2., 3.5, 6.3, 10., 16.); TH = (.5, .8, .95); ND = 13
def jobs(foot, sab=False):
    J = [dict(n="none|main", mode="none"), dict(n="none|alpha", mode="none", al=.876), dict(n="none|back", mode="none", back=True)]
    if sab: return J + [dict(n=f"key|{th}|{mu}|{r}", th=th, mu=mu, sign=-1., **k) for th in TH for mu in MU for r, k in (("main", {}), ("held 3", dict(held=3.)), ("lag", dict(ton=.5)), ("back", dict(back=True)), ("alpha", dict(al=.876)))]
    J += [dict(n=f"const|{mu}|{r}", mode="const", mu=mu, **k) for mu in (0., 2., 3.5) for r, k in (("main", {}), ("held 3", dict(held=3.)), ("lag", dict(ton=.5)), ("back", dict(back=True)), ("alpha", dict(al=.876)))] + [dict(n="inf6|main", mode="inf6"), dict(n="key|0.8|1000.0|main", th=.8, mu=1000.)]
    for th in TH:
        for mu in MU: J += [dict(n=f"key|{th}|{mu}|{r}", th=th, mu=mu, **k) for r, k in (("main", {}), ("held 3", dict(held=3.)), ("lag", dict(ton=.5)), ("back", dict(back=True)), ("alpha", dict(al=.876)), ("over zero", dict(over="zero")), ("over full", dict(over="full")), ("over plan", dict(over="plan")), ("over keep", dict(over="keep")))]
    J += [dict(n=f"const|{mu}|{r}", mode="const", mu=mu, **k) for mu in (6.3, 10., 16.) for r, k in (("main", {}), ("held 3", dict(held=3.)), ("lag", dict(ton=.5)), ("back", dict(back=True)), ("alpha", dict(al=.876)))]      # added after the grade (D5): one stiffness everywhere at the higher grid values, for comparison only
    return J
if __name__ == "__main__":
    if sys.argv[1] == "pairs": build(); sys.exit()
    foot, i, n = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); sab = "sabotage" in sys.argv; z = np.load(SC + "/pairs.npz"); T = {k: z[k].astype(float) for k in z.files}; fn = f"{SC}/p_{'sabotage_' if sab else ''}{foot}_{i}.json"; out = json.load(open(fn)) if os.path.exists(fn) else {}; B = None
    for j in jobs(foot, sab)[i::n]:
        if j["n"] in out: continue
        o = dict(j); nm = o.pop("n"); ton, bk = o.pop("ton", 0.), o.pop("back", False); mu = o.pop("mu", 0.); r, v = T["r"], T["v"]; F = Push(T, foot, mu, **o)
        if bk: B = replay(r, v, Push(T, foot, 0, mode="none"), back=True) if B is None else B; r, v = B
        out[nm] = forecast(T, *replay(r, v, F, ton=ton), range(ND)); json.dump(out, open(fn + ".part", "w")); os.replace(fn + ".part", fn); print(nm, np.round(np.mean(out[nm], 0) * 100, 1), flush=True)

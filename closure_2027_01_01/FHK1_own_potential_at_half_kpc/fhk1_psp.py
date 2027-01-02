#!/usr/bin/env python3
"""FHK1 program P: PSP1's phase spiral extended to Phi(R0, 0.5) - Phi(R0, 0) from Gaia DR4
(FROZEN_CRITERIA.md, f7eedad79d; a copy of PSP1's psp1.py with only the page's section-3 changes).

    python3 -I -B fhk1_psp.py count DATA_DIR        count-only step (stars in the base cylinder; no velocity read)
    python3 -I -B fhk1_psp.py known                 K1, K2
    python3 -I -B fhk1_psp.py gate N                gate mocks L, H, Lns (seeds 11-15) -> fhk1_psp_gate.out / .json
    python3 -I -B fhk1_psp.py sab N                 sabotages S1, S2, S3 -> fhk1_psp_sab.out
    python3 -I -B fhk1_psp.py data DATA_DIR         the DR4 measurement -> fhk1_psp.out, fhk1_psp_results.json

Units: kpc, km/s, Gyr; Phi in km^2/s^2. Self-built; information only; adopts nothing; no gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from numpy.polynomial import legendre as L
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MPD6 = os.path.join(ROOT, "closure_2027_01_01", "MPD6_low_latitude_dr4_jeans")
KZD = os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
MODE = sys.argv[1] if len(sys.argv) > 1 else "known"
LOG = []
T0 = time.time()
G = 4.30091e-6                       # kpc (km/s)^2 / Msun
TU = 0.977792                        # Gyr per kpc/(km/s)
HK = np.array([0.1, 0.3, 0.9])
FG = 2 * math.pi * G * 0.01e9
W21 = (301.8, 6.0)
ZS = 0.5                              # the scored height (page section 3)
LINE = 0.07
# numerical settings (page section 2: may be tuned on development mocks only)
NGL = 24
NEWTON = 30
NM_FEV = 1200
NM_TOL = 0.02


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


# ---------------------------------------------------------------- potentials
def lncosh(x):
    a = np.abs(x); return a + np.log1p(np.exp(-2 * a)) - math.log(2.0)


def phi_est(lrho):
    c = 4 * math.pi * G * 1e9 * np.exp(np.asarray(lrho)) * HK ** 2
    return lambda z: sum(c[k] * lncosh(np.asarray(z) / HK[k]) for k in range(3))


def phi400_of(lrho):
    return float(phi_est(lrho)(0.4))


def phi500_of(lrho):
    return float(phi_est(lrho)(ZS))


def start_lrho(target):
    base = np.log(np.array([0.04, 0.03, 0.01]))
    s = target / phi500_of(base); return base + math.log(s)


def phi_truth(phi500, D):
    Kp = (phi500 - FG * ZS * ZS) / (math.sqrt(ZS * ZS + D * D) - D)
    P = lambda z: Kp * (np.sqrt(z * z + D * D) - D) + FG * z * z
    F = lambda z: -(Kp * z / np.sqrt(z * z + D * D) + 2 * FG * z)
    return P, F


# ---------------------------------------------------------------- angles and frequencies
ZG = np.concatenate([np.linspace(0, 2.0, 2001)[:-1], np.geomspace(2.0, 30.0, 400)])
XGL, WGL = L.leggauss(NGL)


def angles(Phi, z, w):
    """theta (0 at z = 0 moving up), Omega (km/s/kpc), zmax (kpc) at points (z, w) in the even potential Phi."""
    E = 0.5 * w * w + Phi(z)
    PG = Phi(ZG)
    zmax = np.interp(E, PG, ZG)
    zmax = np.maximum(zmax, 1e-6)
    for _ in range(3):                                    # Newton refinement of Phi(zmax) = E
        h = 1e-6 * np.maximum(zmax, 1e-3)
        dP = (Phi(zmax + h) - Phi(zmax - h)) / (2 * h)
        zmax = np.maximum(zmax - (Phi(zmax) - E) / np.maximum(dP, 1e-12), 1e-6)
    az = np.minimum(np.abs(z), zmax)
    u1 = np.arcsin(np.clip(az / zmax, 0, 1))
    def tint(uhi):
        # Gauss-Legendre on [0, uhi] of zmax cos u / sqrt(2 (E - Phi(zmax sin u)))
        uu = 0.5 * uhi[:, None] * (XGL[None, :] + 1)
        f = zmax[:, None] * np.cos(uu) / np.sqrt(np.maximum(2 * (E[:, None] - Phi(zmax[:, None] * np.sin(uu))), 1e-12))
        return 0.5 * uhi * (f * WGL[None, :]).sum(1)
    tq = tint(np.full_like(zmax, 0.5 * math.pi))
    tz = tint(u1)
    Om = 2 * math.pi / (4 * tq)
    a = Om * tz
    th = np.where(z >= 0, np.where(w >= 0, a, math.pi - a), np.where(w < 0, math.pi + a, 2 * math.pi - a))
    return th, Om, zmax


# ---------------------------------------------------------------- the model
CK = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]); SK = 0.06


class Fit:
    def __init__(self, N, zc, wc, zw, ww, even_deg=6, m_list=(1, 2)):
        self.n = N.ravel().astype(float)
        Z, W = np.meshgrid(zc, wc, indexing="ij")
        self.z, self.w = Z.ravel(), W.ravel()
        ev = list(range(0, even_deg + 1, 2))
        cols = []
        Pz = lambda p: L.legval(self.z / zw, [0] * p + [1])
        Pw = lambda q: L.legval(self.w / ww, [0] * q + [1])
        for p in ev:
            for q in ev:
                cols.append(Pz(p) * Pw(q))
        for p in (1, 3):
            for q in (0, 2):
                cols.append(Pz(p) * Pw(q))
        for q in (1, 3):
            for p in (0, 2):
                cols.append(Pz(p) * Pw(q))
        self.Xb = np.array(cols).T
        self.m_list = m_list
        self.nb = self.Xb.shape[1]
        self.beta_b = self._glm(self.Xb, None)[1]
        self.dev0 = self._glm(self.Xb, self.beta_b)[0]
        self.beta = None

    def _dev(self, lam):
        n = self.n
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(n > 0, n * np.log(n / lam), 0.0)
        return 2 * float(np.sum(t - (n - lam)))

    def _glm(self, X, beta):
        if beta is None:
            beta = np.linalg.lstsq(X, np.log(self.n + 0.5), rcond=None)[0]
        eta = np.clip(X @ beta, -50, 50); lam = np.exp(eta); d = self._dev(lam)
        for _ in range(NEWTON):
            g = X.T @ (self.n - lam)
            H = (X * lam[:, None]).T @ X + 1e-8 * np.eye(X.shape[1])
            step = np.linalg.solve(H, g)
            s = 1.0
            while True:
                b2 = beta + s * step; eta = np.clip(X @ b2, -50, 50); l2 = np.exp(eta); d2 = self._dev(l2)
                if d2 <= d + 1e-9 or s < 1e-3:
                    break
                s *= 0.5
            done = abs(d - d2) < 1e-7
            beta, lam, d = b2, l2, d2
            if done:
                break
        return d, beta

    def spiral_cols(self, p):
        lrho, t, dz0, dw0 = p[:3], p[3], p[4], p[5]
        th, Om, zm = angles(phi_est(lrho), self.z + dz0, self.w + dw0)
        ph = th - Om * t / TU
        cols = []
        for m in self.m_list:
            c, s = np.cos(m * ph), np.sin(m * ph)
            for ck in CK:
                g = np.exp(-(zm - ck) ** 2 / (2 * SK * SK))
                cols += [g * c, g * s]
        return np.array(cols).T

    def dev(self, p):
        if not (0.1 <= p[3] <= 1.5 and abs(p[4]) <= 0.08 and abs(p[5]) <= 4.0 and np.all(p[:3] > -14) and np.all(p[:3] < 2)):
            return 1e12
        X = np.hstack([self.Xb, self.spiral_cols(p)])
        b0 = self.beta if self.beta is not None else np.concatenate([self.beta_b, np.zeros(X.shape[1] - self.nb)])
        d, b = self._glm(X, b0)
        if not np.isfinite(d):
            return 1e12
        self.beta = b
        return d

    def fit(self, starts, fev=NM_FEV):
        res = []
        for p0 in starts:
            self.beta = None
            p0 = np.asarray(p0, float)
            simplex = [p0] + [p0 + dp for dp in np.diag([0.3, 0.3, 0.3, 0.08, 0.01, 0.8])]
            r = minimize(self.dev, p0, method="Nelder-Mead",
                         options=dict(maxfev=fev, xatol=1e-3, fatol=NM_TOL, initial_simplex=np.array(simplex)))
            res.append((float(r.fun), r.x.copy(), int(r.nfev)))
        res.sort(key=lambda a: a[0])
        return res


def starts():
    out = []
    for tt in (0.3, 0.6):
        for tg in (380.0, 460.0):
            out.append(np.concatenate([start_lrho(tg), [tt, 0.0, 0.0]]))
    return out


def grid(zw, ww, dz, dw):
    ze = np.round(np.arange(-zw, zw + 1e-9, dz), 6); we = np.round(np.arange(-ww, ww + 1e-9, dw), 6)
    return ze, we, 0.5 * (ze[1:] + ze[:-1]), 0.5 * (we[1:] + we[:-1])


def measure(z, w, zw=0.7, ww=45.0, dz=0.025, dw=2.0, even_deg=6, m_list=(1, 2), fev=NM_FEV, boot=0, seed=1, quiet=False):
    ze, we, zc, wc = grid(zw, ww, dz, dw)
    N, _, _ = np.histogram2d(z, w, bins=[ze, we])
    F = Fit(N, zc, wc, zw, ww, even_deg, m_list)
    res = F.fit(starts(), fev)
    best = res[0]
    p = best[1]
    out = dict(phi500=phi500_of(p[:3]), phi400=phi400_of(p[:3]), p=p.tolist(), dev=best[0], delta=F.dev0 - best[0],
               nstars=int(N.sum()), starts=[(r[0], phi500_of(r[1][:3]), float(r[1][3]), r[2]) for r in res])
    edge = (p[3] < 0.11 or p[3] > 1.49 or abs(p[4]) > 0.079 or abs(p[5]) > 3.95)
    out["edge"] = bool(edge)
    close = [abs(r[1] - out["phi500"]) for r in out["starts"] if r[0] - best[0] <= 9.0]
    out["age_sys"] = float(max(close)) if close else 0.0
    if boot:
        rng = np.random.default_rng(seed); bs = []
        for i in range(boot):
            Nb = rng.poisson(N)
            Fb = Fit(Nb, zc, wc, zw, ww, even_deg, m_list)
            rb = Fb.fit([p], fev=max(300, fev // 2))
            bs.append(phi500_of(rb[0][1][:3]))
        out["boot"] = bs; out["stat"] = float(np.std(bs, ddof=1))
    if not quiet:
        say(f"   N {out['nstars']}  Phi500 {out['phi500']:.1f} (Phi400 {out['phi400']:.1f})  t {p[3]:.3f} Gyr  dz0 {p[4]*1e3:+.1f} pc  dw0 {p[5]:+.2f}  "
            f"Delta {out['delta']:.1f}  edge {edge}  starts " +
            "; ".join(f"[{r[0]-best[0]:.1f}: {r[1]:.1f}, t {r[2]:.2f}, fev {r[3]}]" for r in out["starts"]) +
            (f"  stat {out['stat']:.1f}" if boot else ""))
    return out


# ---------------------------------------------------------------- mocks (page section 5)
SIG = np.array([14.0, 22.0, 40.0]); WTS = np.array([0.5, 0.35, 0.15])
FAMS = {"L": (376.0, 0.2, 0.5, False), "H": (450.0, 0.2, 0.4, False), "Lns": (376.0, 0.2, 0.5, True)}


def mock(fam, N, seed, sab="", rc=0.4, zc=0.7):
    phi500, D, tt, ns = FAMS[fam]
    P, F = phi_truth(phi500, D)
    rng = np.random.default_rng(seed)
    ng = int(N * 2.5)
    zg = np.linspace(0, 3.0, 30001)
    pop = rng.choice(3, size=ng, p=WTS)
    z = np.empty(ng); w = np.empty(ng)
    for k in range(3):
        m = pop == k
        rho = np.exp(-P(zg) / SIG[k] ** 2); cdf = np.cumsum(rho); cdf /= cdf[-1]
        z[m] = np.interp(rng.uniform(size=m.sum()), cdf, zg) * rng.choice([-1, 1], size=m.sum())
        w[m] = rng.normal(0, SIG[k], m.sum())
    w = w + 4.0                                           # the kick
    dt = 0.0005 / TU; nst = int(round(tt / 0.0005))
    a = F(z)
    for _ in range(nst):                                  # leapfrog (kick-drift-kick)
        w += 0.5 * dt * a; z += dt * w; a = F(z); w += 0.5 * dt * a
    if ns:
        keep = rng.uniform(size=ng) < (1 + 0.15 * np.tanh(z / 0.2)) / 1.15
        z, w = z[keep], w[keep]
    n = len(z)
    r = rc * np.sqrt(rng.uniform(size=n))
    zf = z + 0.010; wf = w + 1.0                          # frame offsets of the midplane and the velocity zero
    dzh = zf - 0.0208; d = np.hypot(r, dzh); sb = dzh / np.maximum(d, 1e-9)
    s = np.linspace(0, 1, 40)[None, :] * d[:, None]
    A = np.trapz(1.5 * np.exp(-np.abs((0.0208 - 0.010) + s * sb[:, None]) / 0.1), s, axis=1)
    eps = 1 + 0.015 * rng.normal(size=n)
    zo = 0.0208 + dzh * eps; ro = r * eps; wo = wf + rng.normal(0, 1.0, n)
    sel = (A <= 2.5) & (ro <= rc) & (np.abs(zo) <= zc)
    zo, wo = zo[sel][:N], wo[sel][:N]
    if len(zo) < N:
        say(f"   warning: mock {fam} seed {seed} has {len(zo)} < {N}")
    if sab == "S1":
        wo = -wo
    elif sab == "S2":
        wo = 1.2 * wo
    elif sab == "S3":
        zo = 0.8 * zo
    return zo, wo


def run_mocks(N, seeds, fams=("L", "H", "Lns"), sab="", fev=NM_FEV):
    R = {}
    for f in fams:
        R[f] = []
        for sd in seeds:
            t1 = time.time()
            z, w = mock(f, N, sd, sab)
            say(f" mock {f} seed {sd} sab {sab or 'none'} (truth {FAMS[f][0]:.0f}):")
            o = measure(z, w, fev=fev)
            o["truth"] = FAMS[f][0]; o["bias"] = o["phi500"] / FAMS[f][0] - 1; o["secs"] = time.time() - t1
            say(f"   bias {o['bias']*100:+.1f} %  ({o['secs']:.0f} s)")
            R[f].append(o)
    return R


def gate_summary(R):
    ok = True; mb = {}
    for f, rows in R.items():
        b = np.array([r["bias"] for r in rows]); seen = all(r["delta"] >= 25 for r in rows)
        mb[f] = float(b.mean())
        pf = abs(b.mean()) <= LINE and seen
        ok &= pf
        say(f" family {f}: mean bias {b.mean()*100:+.1f} %  (seed sd {b.std(ddof=1)*100:.1f} %), spiral seen in all: {seen}: "
            f"{'PASS' if pf else 'FAIL'}")
    if "L" in R and "H" in R:
        dL = np.mean([r["phi500"] for r in R["L"]]); dH = np.mean([r["phi500"] for r in R["H"]])
        sep = dH - dL > 40; ok &= sep
        say(f" H minus L: {dH - dL:.1f} (> 40): {'PASS' if sep else 'FAIL'}")
    floor = max(abs(v) for v in mb.values())
    say(f" GATE: {'PASS' if ok else 'FAIL (NOT SOUND)'}; floor (largest |mean bias|) {floor*100:.2f} %")
    return ok, floor


# ---------------------------------------------------------------- known answers
def known():
    ok = True
    from scipy.optimize import least_squares
    zz = np.linspace(0, 0.8, 81)
    for f, (p4, D, _, _) in FAMS.items():
        P, _ = phi_truth(p4, D)
        r = least_squares(lambda q: phi_est(q)(zz) - P(zz), start_lrho(p4))
        v = phi500_of(r.x); pf = abs(v / p4 - 1) <= 0.02; ok &= pf
        say(f" K1 family {f}: estimator form fitted to truth gives Phi500 {v:.1f} vs {p4:.1f} ({(v/p4-1)*100:+.2f} %): {'PASS' if pf else 'FAIL'}")
    nu = 60.0
    Ph = lambda z: 0.5 * nu * nu * np.asarray(z) ** 2
    zt = np.array([0.1, 0.2, -0.15, -0.3, 0.05]); wt = np.array([10.0, -5.0, -20.0, 7.0, 0.5])
    th, Om, zm = angles(Ph, zt, wt)
    ref = np.mod(np.arctan2(nu * zt, wt), 2 * math.pi)
    e1 = float(np.max(np.abs(Om / nu - 1))); e2 = float(np.max(np.abs(np.angle(np.exp(1j * (th - ref))))))
    pf = e1 < 1e-3 and e2 < 1e-3; ok &= pf
    say(f" K2 harmonic: max |Omega/nu - 1| {e1:.2e}, max |theta - atan2| {e2:.2e}: {'PASS' if pf else 'FAIL'}")
    return ok


# ---------------------------------------------------------------- data (page sections 1, 3, 4)
def data_arrays(T, K, cfg, rc=0.4, zcut=0.7, tracer=False, half=None):
    w_ = T["parallax"] - cfg["bias_mult"] * np.nan_to_num(T["tentative_parallax_bias"])
    m = w_ > 0
    if tracer:
        A = T["ag"]; E = T["ebpminrp"]
        with np.errstate(all="ignore"):
            M0 = T["phot_g_mean_mag"] + 5 * np.log10(w_) - 10 - A
            m &= np.isfinite(A) & np.isfinite(E) & (M0 >= -1) & (M0 <= 1) & (T["bp_rp"] - E >= 0.9) & (A <= 2.5) & (1 / w_ <= 0.8)
    sub = {k: v[m] for k, v in T.items()}
    kc = dict(K.BASE_CFG); kc.update(cfg); kc.update(M_lo=-50.0, M_hi=50.0, b_min=0.0, d_max=0.9, dered=False)
    S = K.prepare(sub, kc)
    src = S["src"]
    d = 1.0 / (sub["parallax"][src] - cfg["bias_mult"] * np.nan_to_num(sub["tentative_parallax_bias"][src]))
    dc = d * np.cos(np.radians(sub["b"][src]))
    sel = S["kin"] & (dc <= rc) & (np.abs(S["z"]) <= zcut)
    if half == "inner":
        sel &= S["R"] < kc["R0"]
    elif half == "outer":
        sel &= S["R"] >= kc["R0"]
    return S["z"][sel], S["vz"][sel], int(((dc <= rc) & (np.abs(S["z"]) <= zcut)).sum())


def run_data(data, floor):
    M6 = load("mpd6_mod", os.path.join(MPD6, "mpd6.py"))
    K = M6.K
    T, k2, n0 = M6.read_rows(data)
    LOG.extend(M6.LOG[-1:])
    say(f" K3 (MPD6's file check): {'PASS' if k2 else 'FAIL'}")
    base = dict(zsun=0.0208, bias_mult=1.0)
    out = {"k2": bool(k2)}
    say("BASE (R_c 0.4 kpc, |z| <= 0.7 kpc, |w| <= 45 km/s)")
    z, w, ncyl = data_arrays(T, K, base)
    say(f"   stars in the base cylinder {ncyl}; with single-star RV {len(z)}")
    B = measure(z, w, boot=20, seed=1)
    out["base"] = B
    evaluable = B["delta"] >= 25 and not B["edge"] and B["nstars"] >= 30000
    say(f"   evaluable: {evaluable}")
    V = {}

    def var(name, zz=None, ww_=None, **kw):
        say(f"VARIANT {name}")
        if zz is None:
            cfg = dict(base); cfg.update({k: kw.pop(k) for k in ("zsun", "bias_mult") if k in kw})
            dk = {k: kw.pop(k) for k in ("rc", "zcut", "tracer", "half") if k in kw}
            zz, ww_, _ = data_arrays(T, K, cfg, **dk)
        o = measure(zz, ww_, **kw)
        o["ok"] = bool(o["delta"] >= 25 and not o["edge"])
        V[name] = o
        return o
    var("b_rc0.3", rc=0.3)
    var("c_w40", ww=40.0); var("c_w50", ww=50.0)
    var("d_rc0.5_z0.6", rc=0.5, zcut=0.6, zw=0.6)
    var("e_zsun0", zsun=0.0); var("e_zsun27", zsun=0.027)
    var("f_deg8", even_deg=8)
    var("h_bias0", bias_mult=0.0); var("h_bias2", bias_mult=2.0)
    var("j_m1", m_list=(1,))
    g = var("i_giants", tracer=True)
    ng = g["nstars"]
    # the giants' size counted in the binned window; subsamples of the base stars inside the same window
    inwin = (np.abs(z) <= 0.7) & (np.abs(w) <= 45.0)
    zi, wi = z[inwin], w[inwin]
    subs = []
    for sd in (21, 22, 23, 24, 25):
        rng = np.random.default_rng(sd); idx = rng.choice(len(zi), size=ng, replace=False)
        subs.append(var(f"i_sub{sd}", zz=zi[idx], ww_=wi[idx]))
    var("k_inner", half="inner"); var("k_outer", half="outer")
    groups = {"a": None, "b": ["b_rc0.3"], "c": ["c_w40", "c_w50"], "d": ["d_rc0.5_z0.6"], "e": ["e_zsun0", "e_zsun27"],
              "f": ["f_deg8"], "h": ["h_bias0", "h_bias2"], "j": ["j_m1"]}
    sys_ = {}
    for gk, names in groups.items():
        if names is None:
            sys_[gk] = B["age_sys"]; continue
        sh = [abs(V[n]["phi500"] - B["phi500"]) for n in names if V[n]["ok"]]
        left = [n for n in names if not V[n]["ok"]]
        if left:
            say(f"   variant(s) not evaluable, left out: {left}")
        sys_[gk] = max(sh) if sh else 0.0
    dg = g["phi500"] - B["phi500"]
    s_sub = math.sqrt(np.mean([(s["phi500"] - B["phi500"]) ** 2 for s in subs]))
    sys_["i"] = math.sqrt(max(0.0, dg * dg - s_sub * s_sub))
    say(f"   (i) giants {g['phi500']:.1f} (ok {g['ok']}): raw shift {dg:+.1f}; random subsamples of the same size "
        f"({ng} stars): " + ", ".join(f"{s['phi500']:.1f}" for s in subs) + f"; s_sub {s_sub:.1f}; shift / s_sub {dg / s_sub:+.2f}; "
        f"(i) = {sys_['i']:.1f}")
    pin, pout = V["k_inner"]["phi500"], V["k_outer"]["phi500"]
    sys_["k"] = abs(pin - pout) / 2
    say(f"   (k) cells: inner {pin:.1f} (edge {V['k_inner']['edge']}, N {V['k_inner']['nstars']}), outer {pout:.1f} "
        f"(edge {V['k_outer']['edge']}, N {V['k_outer']['nstars']}); (k) = {sys_['k']:.1f}")
    fl = floor * B["phi500"]
    tot = math.sqrt(B["stat"] ** 2 + sum(v * v for v in sys_.values()) + fl * fl)
    out.update(variants=V, sys=sys_, floor=fl, total=tot, evaluable=bool(evaluable and k2), s_sub=s_sub, giants_shift=dg)
    say("SYSTEMATICS: " + ", ".join(f"({k}) {v:.1f}" for k, v in sys_.items()) + f", floor {fl:.1f}, stat {B['stat']:.1f}")
    say(f"MEASURED Phi500 = {B['phi500']:.1f} +- {B['stat']:.1f} (stat) +- {tot:.1f} (total) km^2/s^2; evaluable {evaluable and k2}")
    say(f"   information: Phi400 of the base fit {B['phi400']:.1f} (PSP1 307.9; Widmark+2021 301.8 +- 6.0)")
    return out


if __name__ == "__main__":
    say(f"FHK1 program P; frozen page f7eedad79d; mode {MODE}")
    if MODE == "count":
        M6 = load("mpd6_mod", os.path.join(MPD6, "mpd6.py"))
        T, k2, n0 = M6.read_rows(sys.argv[2])
        # count only: positions, no velocity map
        w_ = T["parallax"] - np.nan_to_num(T["tentative_parallax_bias"])
        d = 1 / w_; b = np.radians(T["b"])
        zz = d * np.sin(b) + 0.0208
        c = (w_ > 0) & (d * np.cos(b) <= 0.4) & (np.abs(zz) <= 0.7)
        rv = np.isfinite(T["radial_velocity"]) & (T["radial_velocity_origin"] == "all_source_rvs")
        say(f"count: rows {n0}; in the base cylinder (approx. frame) {int(c.sum())}; with single-star RV {int((c & rv).sum())}")
        open(os.path.join(HERE, "fhk1_psp_count.out"), "w").write("\n".join(LOG) + "\n")
    elif MODE == "known":
        ok = known(); say(f"KNOWN: {'PASS' if ok else 'FAIL'}")
    elif MODE == "dev":
        N = int(sys.argv[2]); R = run_mocks(N, (101,), fams=("L", "H"))
    elif MODE == "gate":
        N = int(sys.argv[2]); ok = known()
        R = run_mocks(N, (11, 12, 13, 14, 15))
        g, floor = gate_summary(R); ok &= g
        json.dump(dict(ok=bool(ok), floor=floor, R=R), open(os.path.join(HERE, "fhk1_psp_gate.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "fhk1_psp_gate.out"), "w").write("\n".join(LOG) + "\n")
    elif MODE == "sab":
        N = int(sys.argv[2]); allbite = True
        for s in ("S1", "S2", "S3"):
            R = run_mocks(N, (11,), fams=("L", "H"), sab=s)
            bite = any(abs(r["bias"]) > LINE or r["delta"] < 25 for rows in R.values() for r in rows)
            allbite &= bite
            say(f" SABOTAGE {s}: {'bites' if bite else 'DOES NOT BITE'}")
        say(f" SABOTAGES: {'all bite' if allbite else 'NOT ALL BITE (NOT SOUND)'}")
        open(os.path.join(HERE, "fhk1_psp_sab.out"), "w").write("\n".join(LOG) + "\n")
    elif MODE == "data":
        G_ = json.load(open(os.path.join(HERE, "fhk1_psp_gate.json")))
        sab_txt = open(os.path.join(HERE, "fhk1_psp_sab.out")).read()
        if not G_["ok"] or "NOT ALL BITE" in sab_txt or "all bite" not in sab_txt:
            say("gate or sabotages failed: NOT SOUND; the data are not read"); sys.exit(1)
        R = run_data(sys.argv[2], G_["floor"])
        say(f"run time {time.time() - T0:.0f} s")
        json.dump(R, open(os.path.join(HERE, "fhk1_psp_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "fhk1_psp.out"), "w").write("\n".join(LOG) + "\n")

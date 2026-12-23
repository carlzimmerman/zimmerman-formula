"""DWP1 library: pulls, orbits, speed curves, likelihood tables. Equations: FROZEN_CRITERIA.md section 4, DEPARTURES.md. Reads data/links.tsv only (no speeds)."""
import os, sys, csv, json, math, ctypes, subprocess; import numpy as np; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ.get("DWP1_SCRATCH", "/tmp"); so = os.path.join(SC, "dwp1_orbit.so")
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(HERE + "/dwp1_orbit.c"): t = f"{so}.{os.getpid()}"; subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, HERE + "/dwp1_orbit.c"]); os.replace(t, so)
_f = ctypes.CDLL(so).orbits; _d = ctypes.c_double; _p = np.ctypeslib.ndpointer(float, flags="C"); _f.argtypes = [ctypes.c_int, _p, _p, ctypes.c_int, _p, _d, _d, ctypes.c_int, _d, _d, _d, _d, _p, _d, _p, _p, _p, _p]
G = 4.30091727e-6; KPC = 3.0856775814913673e19; GYR = 3.15576e16 / (KPC / 1e3); H0 = 0.0674; OM = 0.315; OL = 1 - OM; T0 = 13.8 * GYR
A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}; GE = 1.191e-12 * KPC / 1e6; LNR = np.linspace(math.log(0.1), math.log(4000), 500); R = np.exp(LNR); HAL = json.load(open(HERE + "/dwp1_halo.json"))
LINKS = [{k: (v if k in ("companion", "primary") else float(v)) for k, v in q.items()} for q in csv.DictReader(open(HERE + "/data/links.tsv"), delimiter="\t")]
PRI = dict(L0=0.06, L1=0.06, N=0.06, B=0.10, H=0.20); SCAT = dict(L0=0.06, L1=0.06, N=0.06, B=0.10, H=0.25)
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)                                              # g = nu(g_N/a0) g_N solves g^2/(a0+g) = g_N
_L = np.linspace(8, 15.5, 3001); _x = 10 ** (_L - 11.590); _S = np.log10(10 ** _L * 2 * 0.0351 / (_x ** -1.376 + _x ** 0.608)); mhalo = lambda ms: 10 ** np.interp(np.log10(ms), _S, _L)
def nfw(M, r, cut=1.0):
    c = 10 ** (0.905 - 0.101 * (math.log10(M * 0.674) - 12)); R2 = (2 * G * M / (200 * H0 ** 2)) ** (1 / 3); m = lambda q: np.log1p(q) - q / (1 + q); return M * m(c * np.minimum(r / R2, cut)) / m(c)
def cold(b, foot): M = np.array(HAL["m"][foot]); l = math.log10(b); g = HAL["lmb"]; i = min(max(int((l - g[0]) / 0.25), 0), len(g) - 2); w = (l - g[i]) / 0.25; q = (1 - w) * np.log(M[i]) + w * np.log(M[i + 1]); return np.exp(np.interp(LNR, np.log(HAL["r"]), q))
def pull(model, k, foot, hcut=1.0):
    """relative pull on the table's radii, (km/s)^2/kpc"""
    b1, b2 = k["b1"], k["b2"]; M = b1 + b2; gN = G * M / R ** 2
    if model == "N": return gN
    if model == "H": return (G * M + G * (nfw(mhalo(0.6 * k["L1"]), R, hcut) + nfw(mhalo(0.6 * k["L2"]), R, hcut))) / R ** 2
    if model == "B": return G * (b1 * (1 + cold(b1, foot)) + b2 * (1 + cold(b2, foot))) / R ** 2
    a0 = A0[foot]; mu = b1 * b2 / M; v2 = (2 / 3) * math.sqrt(G * a0) * (M ** 1.5 - b1 ** 1.5 - b2 ** 1.5) / mu; ae = v2 ** 2 / (G * M)      # far limit: v^2 = sqrt(G M ae)
    if model == "L0": return gN * nu(gN / ae)
    e = GE / a0; ye = e * e / (1 + e); return gN * nu(np.sqrt((gN / ae) ** 2 + ye ** 2))
TZ = 2 / (3 * math.sqrt(OL) * H0) * math.asinh(math.sqrt(OL / OM) * 21 ** -1.5); HI = H0 * math.sqrt(OM * 21 ** 3 + OL)
def orbits(a, ri, eta, bg=1, ti=None, tend=None, vi=None, eps=0.04):
    n = len(ri); o = [np.empty(n) for _ in range(4)]; _f(n, np.ascontiguousarray(ri, float), np.ascontiguousarray(eta, float), len(LNR), np.log(a), LNR[0], LNR[1] - LNR[0], bg, H0, OM, TZ if ti is None else ti, T0 if tend is None else tend, HI * ri if vi is None else vi, eps, *o); return o
OPT = dict(settled=False, gamma=1.8, bg=1, hcut=1.0, plane=False)
NO, NS = 1500, 12000
def make_clouds(model, foot, bg, hcut, n=NO):
    """orbits today for every link: (link, [r, v_r, v_t, r_i], orbit); the same starting distances and eta for every model"""
    out = np.empty((len(LINKS), 4, n))
    for i, k in enumerate(LINKS): g = np.random.default_rng([11, i]); ri = np.exp(math.log(0.3) + (math.log(110) - math.log(0.3)) * (np.arange(n) + g.random(n)) / n); r, vr, vt, _ = orbits(pull(model, k, foot, hcut), ri, g.random(n), bg); out[i] = r, vr, vt, ri
    return out
_CL = {}
def cloud(model, k, foot, rng, opt):
    """orbits today: ln r, v_r, v_t, weight; sorted by r. From the files of dwp1_clouds.py"""
    q = (model, "any" if model in "HN" else foot, opt["bg"], opt["hcut"] if model == "H" else 1.0)
    if q not in _CL: _CL[q] = np.load(f"{SC}/clouds_{q[0]}_{q[1]}_{q[2]}_{q[3]:.0f}.npy")
    r, vr, vt, ri = _CL[q][k["tag"] if "tag" in k else LINKS.index(k)]; w = ri ** (2 if opt["plane"] else 3); s = np.argsort(r); return np.log(r[s]), vr[s], vt[s], w[s]
def znodes(k, opt, rng, n):
    """distance along the line of sight, drawn from r^-gamma out to 1 Mpc, and from the two distances where both are good"""
    zm = math.sqrt(1e6 - k["Rp_kpc"] ** 2); s = np.linspace(-1, 1, 4001); u = math.asinh(zm / k["Rp_kpc"]); z = k["Rp_kpc"] * np.sinh(u * s); w = np.cosh(u * s) * (k["Rp_kpc"] ** 2 + z * z) ** (-opt["gamma"] / 2)
    if k["dD_kpc"] == k["dD_kpc"]: w = w * np.exp(-0.5 * ((k["dD_kpc"] - z) / k["sig_dD_kpc"]) ** 2)
    c = np.cumsum(w); return np.interp(rng.random(n) * c[-1], c, z)
def speeds(model, k, foot, rng, opt, z=None, cl=None):
    """draws of the speed difference along the line of sight, no errors, no spread"""
    z = znodes(k, opt, rng, NS) if z is None else np.full(NS, z); r = np.sqrt(k["Rp_kpc"] ** 2 + z * z)
    if opt["settled"]: a = pull(model, k, foot, opt["hcut"]) * R ** 3 / (R * R + 1) ** 1.5; return np.sqrt(np.interp(np.log(r), LNR, a * R)) * rng.uniform(-1, 1, NS)
    lr, vr, vt, w = cloud(model, k, foot, rng, opt) if cl is None else cl; c = np.concatenate([[0], np.cumsum(w)]); x = np.log(r); h = 0.06; i = np.searchsorted(lr, x - h); j = np.searchsorted(lr, x + h); few = j - i < 12
    m = np.searchsorted(lr, x); i = np.where(few, np.clip(m - 6, 0, len(lr) - 12), i); j = np.where(few, i + 12, j); q = np.clip(np.searchsorted(c, c[i] + rng.random(NS) * (c[j] - c[i]), side="right") - 1, i, j - 1)
    return vr[q] * z / r + vt[q] * k["Rp_kpc"] / r * np.cos(rng.uniform(0, 2 * math.pi, NS))
DV = 2.5; EDG = np.arange(-250, 250 + DV / 2, DV); VC = 0.5 * (EDG[1:] + EDG[:-1]); LA = np.round(np.arange(-1.2, 1.2001, 0.04), 2); FS = np.linspace(0, 0.5, 11)
def curve(v, model, k, rng, las=LA):
    """p(speed | link) inside +-250 km/s for every ln A: array (A, speed bin)"""
    v = v * np.exp(SCAT[model] * rng.normal(size=NS)); e = math.hypot(k["err_dV"], 1.5); n = rng.normal(size=NS) * e; out = np.empty((len(las), len(VC)))
    for i, l in enumerate(las):
        q = ((v * math.exp(l) + n + 250.0) / DV); q = q[(q >= 0) & (q < len(VC))].astype(np.int64); p = np.bincount(q, minlength=len(VC)).astype(float); s = 1.6; x = np.arange(-6, 7); g = np.exp(-0.5 * (x / s) ** 2); p = np.convolve(np.pad(p, 6, mode="reflect"), g / g.sum(), "valid"); out[i] = p / max(p.sum(), 1e-9) / DV
    return out
def table(model, foot, rng, opt, links=None, zfix=None):
    links = LINKS if links is None else links; return np.stack([curve(speeds(model, k, foot, rng, opt, None if zfix is None else zfix[i]), model, k, rng) for i, k in enumerate(links)]).astype(np.float32)
def lnZ_parts(T, model):
    """log-likelihood pieces on the prior's support: (link, A, f, bin) and ln weights of A"""
    m = np.abs(LA) <= 3.2 * PRI[model]; w = np.exp(-0.5 * (LA[m] / PRI[model]) ** 2); return np.log(np.maximum((1 - FS)[None, None, :, None] * T[:, m][:, :, None, :] + FS[None, None, :, None] / 500.0, 1e-12)).astype(np.float32), np.log(w / w.sum())[None, :, None] - math.log(len(FS))
def lnZ(P, idx):
    """idx (sample, link) speed bins -> ln Z"""
    Q, w = P; s = np.zeros((len(idx),) + Q.shape[1:3], np.float64)
    for i in range(Q.shape[0]): s += np.moveaxis(Q[i][:, :, idx[:, i]], 2, 0)
    s += w; m = s.max((1, 2), keepdims=True); return m[:, 0, 0] + np.log(np.exp(s - m).sum((1, 2)))
def draw(T, model, n, rng, null, lnA=0.0):
    """made-up samples: speed bins (n, links). null: A from its prior, f uniform 0 to 0.3; else A = exp(lnA), f = 0.1"""
    A = np.argmin(np.abs(LA[None] - (rng.normal(0, PRI[model], n) if null else np.full(n, lnA))[:, None]), 1); f = rng.uniform(0, 0.3, n) if null else np.full(n, 0.1); out = np.empty((n, len(T)), np.int64); C = np.cumsum(T, 2); C /= C[:, :, -1:]
    for i in range(len(T)):
        u = rng.random(n); q = (C[i][A] < u[:, None]).sum(1); out[:, i] = np.where(rng.random(n) < f, rng.integers(0, len(VC), n), np.minimum(q, len(VC) - 1))
    return out

#!/usr/bin/env python3
"""INV1 (INV1_CRITERIA.md): residual source tomography, rule 6 run backwards. A data diagnostic, not an action.
The law with NO cold component; Delta_rho = rho_tot - rho_b - rho_phantom per shell on QX18's 7 ellipticals (+ EIM1's B18
gas), RB1's 12 X-COP clusters, RB1's Bullet; SPARC as the control. Readings (a) common phase-space ceiling, (b) gas
proportionality, (c) neither. Information row GRN1 (Hernandez's box, grainy galaxies, Gauss).
    python3 inv1.py            -> inv1.json / inv1.out
    python3 inv1.py --mutate   -> inv1_MUTATE.json / inv1_MUTATE.out (T1, T2, T3; exit 1 unless the twin bites)
Other lanes' code is copied or read, never edited. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, math, csv, time, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; warnings.filterwarnings("ignore")
import numpy as np
np.seterr(all="ignore")
from astropy.io import fits
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data")
MUT = "--mutate" in sys.argv; TAG = "inv1_MUTATE" if MUT else "inv1"; OUT = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))

G, MS, PC = 6.674e-11, 1.989e30, 3.0857e16; KPC = 1e3 * PC; G_KPC = 4.3009172706e-6   # kpc (km/s)^2 / Msun
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}; FOOTS = ("canonical", "alt")
HBAR = 1.054571817e-34; H_PL = 2 * math.pi * HBAR; C_L = 2.99792458e8; EV = 1.602176634e-19
def glaw(gN, a0): gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN ** 2 + a0 * np.maximum(gN, 0.0))
def Mlaw(Mb, r_kpc, a0):
    r = r_kpc * KPC; gN = G * Mb * MS / r ** 2; return float(glaw(gN, a0)) * r ** 2 / G / MS
def Msrc(Mobs, Mb, r_kpc, a0):
    r = r_kpc * KPC; go = G * Mobs * MS / r ** 2; return (go * go / (a0 + go)) * r ** 2 / G / MS - Mb
def sig_iso(Mobs, r_kpc): return math.sqrt(G_KPC * Mobs / (2.0 * r_kpc))
def li(r, m, t):
    r = np.asarray(r, float); m = np.asarray(m, float); t = float(t)
    if t < r[0] or t > r[-1]: return float("nan")
    return float(10 ** np.interp(math.log10(t), np.log10(r), np.log10(m)))
def fermion_eV(Q):
    """Q = rho/sigma^3 in Msun kpc^-3 (km/s)^-3 -> (Pauli g=2, Tremaine-Gunn thermal) masses in eV."""
    Qsi = Q * MS / KPC ** 3 / 1e9; base = Qsi * H_PL ** 3 / (2.0 * (2 * math.pi) ** 1.5)
    return base ** 0.25 * C_L ** 2 / EV, (2 * base) ** 0.25 * C_L ** 2 / EV

# ======================================================== E: QX18's 7 ellipticals (+ EIM1's B18 gas, read-only)
EIMD = os.path.join(REPO, "closure_2026_12_07", "EIM1_elliptical_imf_and_hot_gas_regrade")
DH = {"NGC720": 25.7, "NGC1407": 26.8, "NGC4125": 22.2, "NGC4261": 29.3, "NGC4472": 15.1, "NGC4649": 15.6, "NGC6482": 58.8}
RHO_UNIT = 1e-24 * (3.0857e21) ** 3 / 1.989e33
SIG_STAR = {"NGC720": 235.6, "NGC1407": 264.9, "NGC4125": 238.2, "NGC4261": 296.4, "NGC4472": 280.8, "NGC4649": 329.1, "NGC6482": 316.8}
INP = {r["name"]: r for r in csv.DictReader(l for l in open(os.path.join(EIMD, "eim1_inputs.csv")) if not l.startswith("#"))}
def Mgas_raw(beta, rc, rho0, r):   # = EIM1's
    x = np.linspace(0.0, r, 40001); f = (1 + (x / rc) ** 2) ** (-1.5 * beta) * x ** 2
    return 4 * math.pi * rho0 * RHO_UNIT * float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))
def make_E(d):
    LK = float(d["LK_1e11"]) * 1e11; Re = float(d["Re_kpc"]); Mv = float(d["Mvir_1e12"]) * 1e12
    Rv = float(d["Rvir_kpc"]); c = float(d["c"]); a = Re / 1.8153; rs = Rv / c
    Mfit = float(d["ups_fit"]) * LK; Mh = Mv - Mfit; mc = math.log(1 + c) - c / (1 + c)
    q = INP[d["name"]]; fD = DH[d["name"]] / float(q["gas_DA_Mpc"])
    beta, rc, rho0 = float(q["gas_beta"]), float(q["gas_rc_kpc"]) * fD, float(q["gas_rho0_1e-24gcc"]) * fD ** -0.5
    return dict(name=d["name"], cls="E", Re=Re,
                Mobs=lambda r, Mh=Mh, rs=rs, mc=mc, Mfit=Mfit, a=a: Mh * (math.log(1 + r / rs) - (r / rs) / (1 + r / rs)) / mc + Mfit * r ** 2 / (r + a) ** 2,
                Mstar_k=lambda r, u=float(d["ups_krou"]) * LK, a=a: u * r ** 2 / (r + a) ** 2,
                Mstar_s=lambda r, u=float(d["ups_salp"]) * LK, a=a: u * r ** 2 / (r + a) ** 2,
                Mgas=lambda r, b=beta, rc=rc, r0=rho0: Mgas_raw(b, rc, r0, r),
                edges=[2.0 * Re * 2 ** (0.5 * i) for i in range(5)], r_ap=8.0 * Re, sig_star=SIG_STAR[d["name"]])
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "humphrey2006_ellipticals.tsv")) if not l.startswith("#")]
EL = [make_E(dict(zip(rows[0], r))) for r in rows[1:]]
assert len(EL) == 7

# ======================================================== X: RB1's 12 X-COP clusters (PROF construction restated)
R5J = json.load(open(os.path.join(DATA, "xcop", "xcop_r500_ettori2019.json")))
XD = os.path.join(DATA, "xcop"); XN = sorted(d for d in os.listdir(XD) if os.path.isdir(os.path.join(XD, d)))
PROF = {}
for name in XN:
    p_ = os.path.join(XD, name)
    with fits.open(os.path.join(p_, f"{name}_hydro_mass.fits")) as h: hm = h[1].data.copy()
    with fits.open(os.path.join(p_, f"{name}_fgas_profile.fits")) as h: gas = h[1].data.copy(); r500h = float(h[1].header["R500"])
    st = None
    if os.path.exists(os.path.join(p_, f"{name}_mstar.fits")):
        with fits.open(os.path.join(p_, f"{name}_mstar.fits")) as h: st = h[2].data.copy()
    hr = np.array(hm["RADIUS"], float); hM = np.array(hm["M_FORW"], float); okh = np.isfinite(hM) & (hM > 0)
    gr = np.array(gas["RADIUS"], float) * r500h; gM = np.array(gas["MGAS"], float); okg = np.isfinite(gM) & (gM > 0) & (gr > 0)
    d = dict(hr=hr[okh], hM=hM[okh], gr=gr[okg], gM=gM[okg], R500=R5J[name]["R500"] * 1e3, stars=st is not None)
    if st is not None:
        sr = np.array(st["RADIUS"], float); sM = np.array(st["MSTAR"], float); oks = np.isfinite(sM) & (sM > 0) & (sr > 0)
        d["sr"], d["sM"] = sr[oks], sM[oks]
    PROF[name] = d
WITH = [n for n in XN if PROF[n]["stars"]]
xg = np.geomspace(0.02, 2.0, 60); FR = []
for n in WITH:
    d = PROF[n]; FR.append([(li(d["sr"], d["sM"], x * d["R500"]) / li(d["gr"], d["gM"], x * d["R500"])) if np.isfinite(li(d["gr"], d["gM"], x * d["R500"])) else np.nan for x in xg])
fstar_med = np.nanmedian(np.array(FR), axis=0); okf = np.isfinite(fstar_med)
def fstar(x): return float(np.interp(math.log(x), np.log(xg[okf]), fstar_med[okf]))
def make_X(name):
    d = PROF[name]; R5 = d["R500"]
    Mgas = lambda r, d=d: li(d["gr"], d["gM"], r)
    if d["stars"]: Mst = lambda r, d=d: li(d["sr"], d["sM"], r)
    else: Mst = lambda r, d=d, R5=R5: fstar(r / R5) * li(d["gr"], d["gM"], r)
    Mobs = lambda r, d=d: li(d["hr"], d["hM"], r)
    ok = lambda r: all(np.isfinite([Mobs(r), Mgas(r), Mst(r)]))
    edges = [e * R5 for e in (0.1, 0.2, 0.35, 0.5, 0.75, 1.0)]
    i0 = next((i for i, e in enumerate(edges) if ok(e)), None); used = []
    if i0 is not None:
        for e in edges[i0:]:
            if ok(e): used.append(e)
            else: break
    rap = None
    if ok(R5): rap = R5
    else:
        cand = [r for r in np.linspace(R5, 0.75 * R5, 51) if ok(r)]
        rap = cand[0] if cand else None
    return dict(name=name, cls="X", R500=R5, Mobs=Mobs, Mstar_k=Mst, Mstar_s=Mst, Mgas=Mgas, edges=used, r_ap=rap,
                stars_measured=d["stars"], sig_star=None)
XC = [make_X(n) for n in XN]
HOT = EL + XC

# ======================================================== per-system tomography
def tomo(s, a0, stars="k", sigma="iso", resid="neon", plant=None):
    Ms = s["Mstar_k"] if stars == "k" else s["Mstar_s"]
    Mb = lambda r: Ms(r) + s["Mgas"](r)
    def dM(r):
        if plant is not None and plant[0] == "gas": return plant[1] * s["Mgas"](r)
        v = (s["Mobs"](r) - Mlaw(Mb(r), r, a0)) if resid == "neon" else Msrc(s["Mobs"](r), Mb(r), r, a0)
        if plant is not None and plant[0] == "scale": v *= plant[1][s["name"]]
        return v
    E = s["edges"]; sh = []
    for r1, r2 in zip(E[:-1], E[1:]):
        rm = math.sqrt(r1 * r2); V = 4 * math.pi * (r2 ** 3 - r1 ** 3) / 3
        sg = sig_iso(s["Mobs"](rm), rm) if (sigma == "iso" or s["sig_star"] is None) else s["sig_star"]
        drho = (dM(r2) - dM(r1)) / V
        if plant is not None and plant[0] == "ceiling": drho = plant[1] * sg ** 3
        rgas = (s["Mgas"](r2) - s["Mgas"](r1)) / V
        sh.append(dict(r1=r1, r2=r2, rm=rm, drho=drho, sigma=sg, Q=(drho / sg ** 3) if drho > 0 else None, rho_gas=rgas, ratio_gas=drho / rgas))
    Qs = [x["Q"] for x in sh if x["Q"] is not None]; Qmax = max(Qs) if Qs else None
    inner = False
    if Qmax is not None and sh[0]["Q"] is not None and len(sh) > 1:
        others = [x["Q"] for x in sh[1:] if x["Q"] is not None]
        inner = (not others) or math.log10(sh[0]["Q"]) - math.log10(max(others)) > 0.05
    K = None; dMap = None; Mgap = None; fl = None
    if s["r_ap"] is not None:
        dMap = dM(s["r_ap"]); Mgap = s["Mgas"](s["r_ap"]); K = dMap / Mgap
        fl = dMap / Mlaw(Mb(s["r_ap"]), s["r_ap"], a0)
    k5 = None
    if E and plant is None:
        tot = dM(E[0]) + sum(dM(b) - dM(a) for a, b in zip(E[:-1], E[1:])); k5 = abs(tot / dM(E[-1]) - 1)
    return dict(name=s["name"], cls=s["cls"], shells=sh, Qmax=Qmax, inner_edge=inner, K=K, dM_ap=dMap, Mgas_ap=Mgap, dM_over_Mlaw=fl, k5=k5)

def sd(v): return float(np.std(v, ddof=1)) if len(v) > 1 else float("nan")
def read_ab(T):
    """T: list of tomo dicts for the hot sample -> the two readings."""
    q = [(t["cls"], math.log10(t["Qmax"])) for t in T if t["Qmax"] is not None]
    lq = [x for _, x in q]; qE = [x for c, x in q if c == "E"]; qX = [x for c, x in q if c == "X"]
    a1 = sd(lq); a2 = abs(np.mean(qE) - np.mean(qX)) if qE and qX else float("inf")
    n_noninner = sum(1 for t in T if t["Qmax"] is not None and not t["inner_edge"]); n_q = len(q)
    a3 = n_noninner / n_q if n_q else 0.0
    A = (a1 <= 0.30) and (a2 <= 0.30) and (a3 >= 2.0 / 3.0)
    g = [t for t in T if t["K"] is not None]; pos = [t for t in g if t["dM_ap"] > 0]
    b1 = len(pos) / len(g) if g else 0.0
    lk = [math.log10(t["K"]) for t in pos]; kE = [math.log10(t["K"]) for t in pos if t["cls"] == "E"]; kX = [math.log10(t["K"]) for t in pos if t["cls"] == "X"]
    b2 = sd(lk); b3 = abs(np.mean(kE) - np.mean(kX)) if kE and kX else float("inf")
    B = (b1 >= 0.90) and (b2 <= 0.25) and (b3 <= 0.25)
    word = "(a) AND (b)" if (A and B) else "(a) COMMON CEILING" if A else "(b) GAS-PROPORTIONAL" if B else "(c) NEITHER"
    return dict(a1=a1, a2=a2, a3=a3, n_q=n_q, n_noninner=n_noninner, A=A, wordA="COMMON CEILING" if A else "NO COMMON CEILING",
                b1=b1, n_b=len(g), n_pos=len(pos), b2=b2, b3=b3, B=B, wordB="GAS-PROPORTIONAL" if B else "NOT GAS-PROPORTIONAL", word=word,
                meanQ_E=float(np.mean(qE)) if qE else None, meanQ_X=float(np.mean(qX)) if qX else None, medQ=float(np.median(lq)) if lq else None,
                meanK_E=float(np.mean(kE)) if kE else None, meanK_X=float(np.mean(kX)) if kX else None, sdK_X=sd(kX), medK_X=float(np.median(kX)) if kX else None)

# ======================================================== SPARC control (QX5's loader, read via exec as QX20 does)
def sparc_load():
    src = open(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py")).read()
    cut = src.index("XC, SP, EL, LE, GR = ")
    NS = {"__file__": os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"), "__name__": "qx5_lib"}
    exec(compile(src[:cut], "qx5_lib", "exec"), NS); return NS["sparc"]()
SP = sparc_load()
def sparc_med(a0, newton=False):
    fr = []
    for g in SP:
        gN = g["vb2"] / g["R"]; go = g["V"] ** 2 / g["R"]; gl = gN if newton else glaw(gN, a0)
        fr.extend(list(1.0 - gl / go))
    return float(np.median(fr)), len(fr)

# ======================================================== Bullet: RB1's own code, copied by exec of its block
RBSRC = open(os.path.join(REPO, "closure_2026_11_09", "RB1_form_b_hot_systems", "rb1.py")).read()
i1 = RBSRC.index("# ------------------------------------------------------------------ UX6's Bullet model")
i2 = RBSRC.index("# ------------------------------------------------------------------ statistics")
BNS = {"np": np, "math": math, "TRAPZ": TRAPZ}; exec(compile(RBSRC[i1:i2], "rb1_bullet", "exec"), BNS)
RB1_M300 = (1.1121486606843881e14, 7.337285123797883e13)
def bullet_law_M300(a0):
    BNS["EXTRA"]["f"] = BNS["mk_extra"]([0.0, 0.0], "gal"); sp = {"x": dict(form="CAND", k=0.0, a0=a0)}; out = []
    for c in (BNS["BCG1"], BNS["BCG3"]):
        sf = BNS["surface"](sp, c[0], c[1], 300.0); out.append(BNS["M2D"](c[0], c[1], 300.0, BNS["plum_of"](sp["x"])) + sf["x"])
    return out
def bullet_gas300():
    return [BNS["M2D"](c[0], c[1], 300.0, BNS["GAS"]) for c in (BNS["BCG1"], BNS["BCG3"])]

# ======================================================== GRN1: Gauss checks on RB1's Bullet (my own flux code, 3D comps)
BG, BK, BM = BNS["BG_G"], BNS["BKPC"], BNS["BMSUN"]
def comps_smooth(): return np.array([(M, a, x, y, 0.0) for (M, a, x, y) in BNS["GAS"]] + [(M, a, x, y, 0.0) for (M, a, x, y) in BNS["GAL"]], float)
def comps_grainy(seed=20261207, n=(164, 55), a_cl=2.0):
    rng = np.random.default_rng(seed); out = [(M, a, x, y, 0.0) for (M, a, x, y) in BNS["GAS"]]
    for (M, a, x, y), k in zip(BNS["GAL"], n):
        u = rng.uniform(1e-12, 1.0, k); r = a / np.sqrt(u ** (-2.0 / 3.0) - 1.0)
        ct = rng.uniform(-1, 1, k); ph = rng.uniform(0, 2 * math.pi, k); stt = np.sqrt(1 - ct ** 2)
        for i in range(k): out.append((M / k, a_cl, x + r[i] * stt[i] * math.cos(ph[i]), y + r[i] * stt[i] * math.sin(ph[i]), r[i] * ct[i]))
    return np.array(out, float)
def gN_field(X, Y, Z, C):
    gx = np.zeros_like(X); gy = np.zeros_like(X); gz = np.zeros_like(X)
    for M, a, xc, yc, zc in C:
        dx = X - xc; dy = Y - yc; dz = Z - zc; f = -BG * M * BM / ((dx * dx + dy * dy + dz * dz + a * a) ** 1.5 * BK ** 3) * BK
        gx += f * dx; gy += f * dy; gz += f * dz
    return gx, gy, gz
def extra_dot(F, nvec, a0, reg=True):
    gx, gy, gz = F; gy = gy + (a0 / 1000.0 if reg else 0.0); g = np.sqrt(gx * gx + gy * gy + gz * gz)
    m = BNS["blaw"](g, a0) / np.maximum(g, 1e-300) - 1.0
    return m * (gx * nvec[0] + gy * nvec[1] + gz * nvec[2])
def zsym(Z, n_in, n_out, z_in=1500.0):
    zp = np.concatenate([np.linspace(0.0, z_in, n_in + 1), np.geomspace(z_in, Z, n_out + 1)[1:]]); return np.concatenate([-zp[::-1], zp[1:]])
FAC = BK ** 2 / (4 * math.pi * BG) / BM
class Surf:
    """A closed surface as a list of (points X,Y,Z, outward normal, weights); the Newtonian field is computed once."""
    def __init__(self, parts, C):
        self.parts = [(n, w, gN_field(X, Y, Z, C)) for (X, Y, Z, n, w) in parts]
    def phantom(self, a0, reg=True): return -sum(float(np.sum(extra_dot(F, n, a0, reg) * w)) for (n, w, F) in self.parts) * FAC
def trap_w(x):
    w = np.zeros_like(x); d = np.diff(x); w[:-1] += 0.5 * d; w[1:] += 0.5 * d; return w
def cyl_parts(x0, y0, R, Zb, nphi=720, nrho=300):
    zz = zsym(Zb, 600, 400); ph = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi; CP, SPh = np.cos(ph), np.sin(ph)
    X = x0 + R * CP[:, None] * np.ones((1, len(zz))); Y = y0 + R * SPh[:, None] * np.ones((1, len(zz))); Zg = np.broadcast_to(zz[None, :], X.shape)
    W = (2 * math.pi / nphi) * R * trap_w(zz)[None, :] * np.ones((nphi, 1))
    parts = [(X, Y, np.array(Zg), (CP[:, None], SPh[:, None], 0.0), W)]
    rho = np.linspace(0.0, R, nrho + 1); Xc = x0 + rho[:, None] * CP[None, :]; Yc = y0 + rho[:, None] * SPh[None, :]
    Wc = trap_w(rho)[:, None] * rho[:, None] * (2 * math.pi / nphi) * np.ones((1, nphi))
    for s in (1.0, -1.0): parts.append((Xc, Yc, np.full_like(Xc, s * Zb), (0.0, 0.0, s), Wc))
    return parts
def box_parts(x0, x1, y0, y1, Zb, h=4.0):
    xs = np.arange(x0, x1 + 1e-9, h); ys = np.arange(y0, y1 + 1e-9, h); zz = zsym(Zb, 600, 400); parts = []
    for xv, s in ((x0, -1.0), (x1, 1.0)):
        Y, Z = np.meshgrid(ys, zz, indexing="ij"); parts.append((np.full_like(Y, xv), Y, Z, (s, 0.0, 0.0), np.outer(trap_w(ys), trap_w(zz))))
    for yv, s in ((y0, -1.0), (y1, 1.0)):
        X, Z = np.meshgrid(xs, zz, indexing="ij"); parts.append((X, np.full_like(X, yv), Z, (0.0, s, 0.0), np.outer(trap_w(xs), trap_w(zz))))
    for zv, s in ((-Zb, -1.0), (Zb, 1.0)):
        X, Y = np.meshgrid(xs, ys, indexing="ij"); parts.append((X, Y, np.full_like(X, zv), (0.0, 0.0, s), np.outer(trap_w(xs), trap_w(ys))))
    return parts
def sph_parts(c, R, nth=300, nph=600):
    xg_, wg = np.polynomial.legendre.leggauss(nth); ph = (np.arange(nph) + 0.5) * 2 * math.pi / nph
    st = np.sqrt(1 - xg_ ** 2); nx = st[:, None] * np.cos(ph)[None, :]; ny = st[:, None] * np.sin(ph)[None, :]; nz = xg_[:, None] * np.ones((1, nph))
    W = R * R * wg[:, None] * (2 * math.pi / nph) * np.ones((1, nph))
    return [(c[0] + R * nx, c[1] + R * ny, c[2] + R * nz, (nx, ny, nz), W)]
def M2D_comps(x0, y0, R, C, nrho=600, nphi=1440):
    rho = np.linspace(0.0, R, nrho + 1); ph = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
    X = x0 + rho[:, None] * np.cos(ph)[None, :]; Y = y0 + rho[:, None] * np.sin(ph)[None, :]; S = np.zeros_like(X)
    for M, a, xc, yc, zc in C: S += BNS["sig_pl"](np.sqrt((X - xc) ** 2 + (Y - yc) ** 2), M, a)
    return float(TRAPZ(np.sum(S, axis=1) * (2 * math.pi / nphi) * rho, rho))
def M_box_baryons(C, x0, x1, y0, y1, Zb):
    """Plummer mass inside the box by Gauss on the Newtonian field (same faces, coarse)."""
    tot = 0.0
    for (X, Y, Z, n, w) in box_parts(x0, x1, y0, y1, Zb, h=5.0):
        gx, gy, gz = gN_field(X, Y, Z, C); tot += float(np.sum((gx * n[0] + gy * n[1] + gz * n[2]) * w))
    return -tot * FAC

# ======================================================== run
RES = dict(tag=TAG, criteria="INV1_CRITERIA.md (origin f5e510baac)", note="kappa = 1/2 and 5.41 FITTED; adopts nothing; a diagnostic, not an action", foot={})
P(f"INV1 {'MUTATE' if MUT else 'MAIN'}: residual source tomography (rule 6 off). Hot sample: {len(EL)} ellipticals + {len(XC)} X-COP "
  f"({len(WITH)} with measured stars). Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing.")
for s in XC: P(f"  X-COP {s['name']:8s} shells {len(s['edges']) - 1 if s['edges'] else 0} "
               f"({', '.join(f'{e / s['R500']:.2f}' for e in s['edges'])} R500); aperture {'%.2f R500' % (s['r_ap'] / s['R500']) if s['r_ap'] else 'NONE (dropped from b)'}; stars {'measured' if s['stars_measured'] else 'imputed (RB1 median f*)'}")

ctrl_ok = True; MAINREAD = {}
for f in FOOTS:
    a0 = A0[f]; o = {}
    # controls
    k1, nsp = sparc_med(a0); k2, _ = sparc_med(a0, newton=True)
    Dk = float(np.mean([np.mean([math.log10(s["Mobs"](m * s["Re"]) / Mlaw(s["Mstar_k"](m * s["Re"]), m * s["Re"], a0)) for m in (2, 4, 8)]) for s in EL]))
    K3 = abs(Dk - {"canonical": 0.2099, "alt": 0.1888}[f])
    T = [tomo(s, a0) for s in HOT]; K5 = max(t["k5"] for t in T if t["k5"] is not None)
    o["controls"] = dict(K1_sparc_median=k1, K1_n=nsp, K1_pass=abs(k1) <= 0.10, K2_newton_median=k2, K2_pass=k2 >= 0.25,
                         K3_D=Dk, K3_diff=K3, K3_pass=K3 <= 1e-3, K5_max=K5, K5_pass=K5 <= 1e-9)
    if not MUT:
        P(); P(f"[{f}] a0 {a0:.4e}")
        P(f"[{f}] K1 SPARC median (M_obs - M_law)/M_obs over {nsp} points {k1:+.4f} (line |.| <= 0.10) -> {'PASS' if abs(k1) <= 0.10 else 'FAIL'}")
        P(f"[{f}] K2 Newton twin on SPARC median {k2:+.4f} (line >= 0.25) -> {'PASS' if k2 >= 0.25 else 'FAIL'}")
        P(f"[{f}] K3 E model D (Kroupa, no gas) {Dk:+.4f} vs QX18 {'0.2099' if f == 'canonical' else '0.1888'}: |diff| {K3:.1e} (line 1e-3) -> {'PASS' if K3 <= 1e-3 else 'FAIL'}")
        P(f"[{f}] K5 shell bookkeeping max rel {K5:.1e} (line 1e-9) -> {'PASS' if K5 <= 1e-9 else 'FAIL'}")
    R = read_ab(T); o["main"] = R; MAINREAD[f] = (R, T)
    o["systems"] = [dict(name=t["name"], cls=t["cls"], Qmax=t["Qmax"], inner_edge=t["inner_edge"], K=t["K"], dM_ap=t["dM_ap"], Mgas_ap=t["Mgas_ap"],
                         dM_over_Mlaw=t["dM_over_Mlaw"], shells=t["shells"]) for t in T]
    if not MUT:
        P(f"[{f}] per system: log10 Q_max [Msun kpc^-3 (km/s)^-3] (inner edge?), K = Delta_M/M_gas at aperture, Delta_M/M_law, shell Delta_rho/rho_gas")
        for t in T:
            P(f"[{f}]   {t['cls']} {t['name']:8s} logQmax {('%+.3f' % math.log10(t['Qmax'])) if t['Qmax'] else '  none'}{' (inner)' if t['inner_edge'] else '        '} "
              f"K {('%+.3f' % t['K']) if t['K'] is not None else ' n/a'}  dM/Mlaw {('%+.3f' % t['dM_over_Mlaw']) if t['dM_over_Mlaw'] is not None else ' n/a'}  "
              f"drho/rho_gas {', '.join('%+.2f' % x['ratio_gas'] for x in t['shells'])}")
        P(f"[{f}] (a) a1 sd log Q_max {R['a1']:.3f} (<= 0.30); a2 class gap {R['a2']:.3f} (<= 0.30; mean E {R['meanQ_E']:+.3f}, X {R['meanQ_X']:+.3f}); "
          f"a3 not-at-inner-edge {R['n_noninner']}/{R['n_q']} = {R['a3']:.3f} (>= 0.667) -> {R['wordA']}")
        P(f"[{f}] (b) b1 Delta_M > 0 in {R['n_pos']}/{R['n_b']} = {R['b1']:.3f} (>= 0.90); b2 sd log K {R['b2']:.3f} (<= 0.25); "
          f"b3 class gap {R['b3']:.3f} (<= 0.25; mean log K E {R['meanK_E']}, X {R['meanK_X']:+.3f}) -> {R['wordB']}")
        # fermion masses (information)
        mP_E, mT_E = fermion_eV(10 ** R["meanQ_E"]); mP_X, mT_X = fermion_eV(10 ** R["meanQ_X"]); mP_m, mT_m = fermion_eV(10 ** R["medQ"])
        o["fermion_eV"] = dict(E=(mP_E, mT_E), X=(mP_X, mT_X), median=(mP_m, mT_m))
        P(f"[{f}] information only (no particle adopted): fermion mass from the mean Q_max, Pauli g=2 / Tremaine-Gunn: E {mP_E:.1f} / {mT_E:.1f} eV, "
          f"X {mP_X:.2f} / {mT_X:.2f} eV, median of all {mP_m:.2f} / {mT_m:.2f} eV")
        # brackets
        br = {}
        for lab, kw, samp in (("Salpeter stars (E)", dict(stars="s"), HOT), ("stellar sigma (E)", dict(sigma="star"), HOT),
                              ("inverse-law source M_src", dict(resid="src"), HOT), ("7 X-COP with measured stars", {}, EL + [s for s in XC if s["stars_measured"]])):
            Rb = read_ab([tomo(s, a0, **kw) for s in samp]); br[lab] = Rb
            P(f"[{f}] bracket {lab}: a1 {Rb['a1']:.3f} a2 {Rb['a2']:.3f} a3 {Rb['a3']:.2f} -> {Rb['wordA']}; b1 {Rb['b1']:.2f} b2 {Rb['b2']:.3f} b3 {Rb['b3']:.3f} -> {Rb['wordB']}")
        o["brackets"] = br
        # Combes / Famaey comparisons (information)
        Xt = [t for t in T if t["cls"] == "X" and t["K"] is not None]
        med_fl = float(np.median([t["dM_over_Mlaw"] for t in Xt])); inner_ratio = [t["shells"][0]["ratio_gas"] for t in T if t["cls"] == "X" and t["shells"]]
        o["info"] = dict(X_sdlogK=R["sdK_X"], X_medlogK=R["medK_X"], X_med_dM_over_Mlaw=med_fl, X_inner_shell_drho_over_rhogas_median=float(np.median(inner_ratio)))
        P(f"[{f}] information: X-COP only, log K median {R['medK_X']:+.3f} (K {10 ** R['medK_X']:.2f}), sd {R['sdK_X']:.3f} dex over {len(Xt)}; "
          f"median Delta_M/M_law at the aperture {med_fl:.3f} (Combes M_dark/M_MOND 0.53 simple, 0.41 RAR); "
          f"inner shell Delta_rho/rho_gas median {np.median(inner_ratio):.2f} (Famaey+24 ~10 inside ~400 kpc)")
        # Bullet K (projected, information)
        m3 = bullet_law_M300(a0); g3 = bullet_gas300(); obs = (3.5e14, 2.3e14)
        kb = [(obs[i] - m3[i]) / g3[i] for i in range(2)]
        o["bullet"] = dict(M300_law=m3, gas300=g3, K300=kb)
        if f == "canonical":
            k4 = max(abs(m3[i] / RB1_M300[i] - 1) for i in range(2)); o["controls"]["K4_rel"] = k4; o["controls"]["K4_pass"] = k4 <= 5e-3
            P(f"[{f}] K4 copied Bullet code law-only M300 {m3[0]:.4e} / {m3[1]:.4e} vs RB1 {RB1_M300[0]:.4e} / {RB1_M300[1]:.4e}: max rel {k4:.1e} (line 5e-3) -> {'PASS' if k4 <= 5e-3 else 'FAIL'}")
        P(f"[{f}] Bullet (projected 300 kpc cylinders, not graded): law-only M300 {m3[0]:.3e} / {m3[1]:.3e}, gas {g3[0]:.3e} / {g3[1]:.3e}; "
          f"K300 = (obs - law)/gas {kb[0]:.2f} / {kb[1]:.2f} (main / sub)")
        c = o["controls"]; okf_ = c["K1_pass"] and c["K2_pass"] and c["K3_pass"] and c["K5_pass"] and c.get("K4_pass", True)
        ctrl_ok = ctrl_ok and okf_
        o["word"] = R["word"] if okf_ else "NOT EVALUABLE"
        P(f"[{f}] WORD: {o['word']}  [(a) {R['wordA']}; (b) {R['wordB']}]")
    RES["foot"][f] = o

if MUT:
    allok = True; flip = False
    for f in FOOTS:
        a0 = A0[f]; R0, T0_ = MAINREAD[f]
        Q0 = 10 ** R0["medQ"]
        R1 = read_ab([tomo(s, a0, plant=("gas", 2.0)) for s in HOT])
        R2 = read_ab([tomo(s, a0, plant=("ceiling", Q0)) for s in HOT])
        names = sorted(s["name"] for s in HOT); sc = {n: 10 ** (0.5 if i % 2 == 0 else -0.5) for i, n in enumerate(names)}
        R3 = read_ab([tomo(s, a0, plant=("scale", sc)) for s in HOT])
        t1 = R1["B"]; t2 = R2["A"]; t3 = (not R3["B"]) and (not R3["A"])
        fl = (R1["B"] != R0["B"]) or (R2["A"] != R0["A"]); flip = flip or fl; allok = allok and t1 and t2 and t3
        RES["foot"][f]["mutate"] = dict(T1=R1, T2=R2, T3=R3, T1_ok=t1, T2_ok=t2, T3_ok=t3, flips_main=fl)
        P(f"[{f}] T1 planted Delta_M = 2 M_gas: b1 {R1['b1']:.2f} b2 {R1['b2']:.3f} b3 {R1['b3']:.3f} -> {R1['wordB']} ({'as required' if t1 else 'NOT as required'})")
        P(f"[{f}] T2 planted Delta_rho = Q0 sigma^3 (log Q0 {math.log10(Q0):+.3f}): a1 {R2['a1']:.3f} a2 {R2['a2']:.3f} a3 {R2['a3']:.2f} -> {R2['wordA']} ({'as required' if t2 else 'NOT as required'})")
        P(f"[{f}] T3 scrambled x10^(+-0.5): {R3['wordA']}, {R3['wordB']} ({'as required' if t3 else 'NOT as required'}); a planted twin flips a main reading: {fl}")
    bites = allok and flip
    P(f"MUTATE: {'BITES' if bites else 'DOES NOT BITE'}")
    RES["mutate_bites"] = bites

if not MUT:
    # ==================================================== GRN1 information row
    P(); P("GRN1 (information; one control K7): RB1's Bullet model, law only, galaxies smooth vs grainy (219 clumps, a = 2 kpc, seed 20261207)")
    P("  Hernandez arXiv:2604.10811 v3 as read: QUMOND 9.985e14 (text) / 9.989e14 (Table 1) vs R26 kappa 12.922e14 in 1500 x 1100 kpc: "
      f"{9.985 / 12.922:.3f} / {9.989 / 12.922:.3f}; residual 2.933e14 (Sec IV) / 2.937e14; M_p 7.240e14 on baryons 2.748e14")
    t1 = time.time(); g = {}; CS, CG = comps_smooth(), comps_grainy()
    Mb_tot = float(CS[:, 0].sum()); cm = np.array([float((CS[:, 0] * CS[:, k]).sum()) / Mb_tot for k in (2, 3, 4)])
    BOX = (-340.0, 1160.0, -440.0, 660.0)
    for lab, C in (("smooth", CS), ("grainy", CG)):
        S = dict(cyl1=Surf(cyl_parts(0.0, 0.0, 300.0, 18000.0), C), cyl3=Surf(cyl_parts(820.0, 220.0, 300.0, 18000.0), C),
                 box25=Surf(box_parts(*BOX, 25000.0), C), box2=Surf(box_parts(*BOX, 2000.0), C),
                 sph3=Surf(sph_parts(cm, 3000.0), C), sph10=Surf(sph_parts(cm, 10000.0), C))
        bary = dict(cyl1=M2D_comps(0.0, 0.0, 300.0, C), cyl3=M2D_comps(820.0, 220.0, 300.0, C), box25=M_box_baryons(C, *BOX, 25000.0))
        g[lab] = dict(S=S, bary=bary)
    P(f"  (fields computed in {time.time() - t1:.0f} s) baryons total {Mb_tot:.4e} Msun; in the box (Gauss, smooth / grainy) {g['smooth']['bary']['box25']:.4e} / {g['grainy']['bary']['box25']:.4e}; "
      f"projected in 300 kpc BCG1 {g['smooth']['bary']['cyl1']:.4e} / {g['grainy']['bary']['cyl1']:.4e}, BCG3 {g['smooth']['bary']['cyl3']:.4e} / {g['grainy']['bary']['cyl3']:.4e}")
    GR = {}
    for lab_a, a0 in (("canonical", A0["canonical"]), ("alt", A0["alt"]), ("a0 1.2e-10", 1.2e-10)):
        ph = {k: {lab: g[lab]["S"][k].phantom(a0) for lab in g} for k in g["smooth"]["S"]}
        gain = {k: ph[k]["grainy"] / ph[k]["smooth"] - 1 for k in ph}; far = {lab: 1 - ph["box2"][lab] / ph["box25"][lab] for lab in g}
        k7 = abs(gain["sph10"]); scale = math.sqrt(2.748e14 / g["smooth"]["bary"]["box25"])
        GR[lab_a] = dict(phantom=ph, gain=gain, far_share=far, K7=k7, K7_pass=k7 <= 0.01, box_scaled_smooth=ph["box25"]["smooth"] * scale)
        P(f"  [{lab_a}] phantom (smooth -> grainy, gain): BCG1 cyl {ph['cyl1']['smooth']:.4e} -> {ph['cyl1']['grainy']:.4e} ({gain['cyl1']:+.3%}); "
          f"BCG3 cyl {ph['cyl3']['smooth']:.4e} -> {ph['cyl3']['grainy']:.4e} ({gain['cyl3']:+.3%})")
        P(f"  [{lab_a}] box +-25 Mpc {ph['box25']['smooth']:.4e} -> {ph['box25']['grainy']:.4e} ({gain['box25']:+.3%}); box +-2 Mpc {ph['box2']['smooth']:.4e} -> {ph['box2']['grainy']:.4e}; "
          f"share from |z| > 2 Mpc {far['smooth']:.3f} / {far['grainy']:.3f}")
        P(f"  [{lab_a}] spheres about the barycentre: 3 Mpc {ph['sph3']['smooth']:.4e} -> {ph['sph3']['grainy']:.4e} ({gain['sph3']:+.3%}); "
          f"10 Mpc {ph['sph10']['smooth']:.4e} -> {ph['sph10']['grainy']:.4e} ({gain['sph10']:+.3%}) -> K7 (|.| <= 1 %) {'PASS' if k7 <= 0.01 else 'FAIL'}")
        P(f"  [{lab_a}] box phantom smooth {ph['box25']['smooth']:.3e}, scaled by sqrt(2.748e14 / box baryons) {GR[lab_a]['box_scaled_smooth']:.3e} vs Hernandez M_p 7.240e14 (ratio {GR[lab_a]['box_scaled_smooth'] / 7.240e14:.3f})")
    RES["GRN1"] = dict(GR=GR, baryons=dict(total=Mb_tot, smooth=g["smooth"]["bary"], grainy=g["grainy"]["bary"]), n_clumps=int(len(CG) - len(BNS["GAS"])))
    k7all = all(v["K7_pass"] for v in GR.values()); RES["GRN1"]["K7_all"] = k7all
    P(f"  K7 Gauss (monopole fixed at 10 Mpc) on all three a0: {'PASS' if k7all else 'FAIL'}")
    P(); P("FINAL: " + "; ".join(f"{f} {RES['foot'][f]['word']}" for f in FOOTS) + f". Controls {'all pass' if ctrl_ok else 'NOT all pass'}.")
P(f"kappa = 1/2 and 5.41 FITTED. Adopts nothing. Run {time.time() - T0:.0f} s.")
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else (bool(x) if isinstance(x, np.bool_) else str(x)))
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if (not MUT or RES.get("mutate_bites")) else 1)

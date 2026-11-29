#!/usr/bin/env python3
"""LCU1: LCDM with its own published ingredients, fixed in advance, on the HUD wall and on matched SPARC dwarfs.
Criteria: FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt), frozen before any LCDM number was compared with data.

    python3 lcu1.py            -> lcu1.out, lcu1.json, lcu1_table.csv
    python3 lcu1.py --mutate   -> lcu1_MUTATE.out (halo mass -> 0: every LCDM combination must equal Newton)

HUD rows, baryons, radii and the HIW1 central V_c are reused read-only: hiw1.py is executed up to its main block
(not edited) and the V_c column is read from hiw1_table.csv.  SPARC rows copy UDP1's R5 selection.
Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings never pooled.  Cold dark energy is the record's
gravitating field component, never a particle; LCDM's component is called LCDM's halo."""
import os, sys, json, math, csv, time, warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np
from scipy.optimize import brentq
from scipy.stats import kstest, binom, norm

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "lcu1_MUTATE" if MUT else "lcu1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ HIW1 executed up to main (read-only reuse)
HIW = os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1.py")
src = open(HIW).read()
cut = src.index('if __name__ == "__main__":')
argv_save = sys.argv[:]; sys.argv = [HIW]          # hiw1's own MUT flag stays False: the law is never mutated here
NS = {"__file__": HIW, "__name__": "hiw1_exec"}
exec(compile(src[:cut], HIW, "exec"), NS)
sys.argv = argv_save
HUD, hud_pred, CENTRAL, gl_h, A0, A0_MOND, DATA = (NS[k] for k in ("HUD", "hud_pred", "CENTRAL", "gl", "A0", "A0_MOND", "DATA"))
G, MSUN, KPC = NS["G"], NS["MSUN"], NS["KPC"]
LN10 = math.log(10.0)
def gl(x):
    x = np.asarray(x, float); return 0.5 * x + np.sqrt(0.25 * x * x + x)
HT = {t["name"]: t for t in csv.DictReader(open(os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1_table.csv"))) if t["set"] == "HUD"}

# ------------------------------------------------------------------ cosmology / halo machinery
h = 0.7
RHOC = 277.5 * h * h                     # Msun / kpc^3
DVIR = 102.5                             # Bryan-Norman, Omega_m 0.31, x rho_crit
GK = 4.30091e-6                          # kpc (km/s)^2 / Msun
FB = 0.157
def RDelta(M, D): return (3 * M / (4 * math.pi * D * RHOC)) ** (1 / 3)
def fnfw(x): return np.log1p(x) - x / (1 + x)
def logc_DM(lM, kind, dnorm=0.0):
    if kind == "200": return 0.905 - 0.101 * (lM + math.log10(h) - 12) + dnorm
    return 1.025 - 0.097 * (lM + math.log10(h) - 12) + dnorm
def dc14_abg(X):
    X = np.clip(X, -4.1, -1.3)
    a = 2.94 - np.log10((10 ** (X + 2.33)) ** -1.08 + (10 ** (X + 2.33)) ** 2.29)
    b = 4.23 + 1.34 * X + 0.26 * X * X
    g = -0.06 + np.log10((10 ** (X + 2.56)) ** -0.68 + 10 ** (X + 2.56))
    return a, b, g
UG = np.logspace(-5, 0, 600)
def m_abg(y, a, b, g):
    """int_0^y t^(2-g) (1+t^a)^(-(b-g)/a) dt, vectorised over draws."""
    t = y[:, None] * UG[None, :]
    f = t ** (3 - g[:, None]) * (1 + t ** a[:, None]) ** (-(b - g)[:, None] / a[:, None])
    lt = np.log(t)
    inner = (y * UG[0]) ** (3 - g) / (3 - g)
    return np.trapezoid(f, lt, axis=1) + inner if hasattr(np, "trapezoid") else np.trapz(f, lt, axis=1) + inner

def Mhalo_enc(R_kpc, lM, c, kind, prof, X=None, rh=None):
    """enclosed halo mass (Msun) at R for draws lM (log M_Delta), c (concentration)."""
    D = 200.0 if kind == "200" else DVIR
    M = 10 ** lM; Rd = (3 * M / (4 * math.pi * D * RHOC)) ** (1 / 3)
    if prof == "NFW" or prof == "cNFW":
        rs = Rd / c; Me = M * fnfw(R_kpc / rs) / fnfw(c)
        if prof == "cNFW":
            Mrs = M * fnfw(1.0) / fnfw(c)
            tdyn = 2 * math.pi * np.sqrt(rs ** 3 / (GK * Mrs)) * 0.9778          # Gyr
            n = np.tanh(0.04 * 14.0 / tdyn); rc = 1.75 * rh
            Me = Me * np.tanh(R_kpc / rc) ** n
        return Me
    a, b, g = dc14_abg(X)
    cc = c * (1 + 0.00003 * np.exp(3.4 * (np.clip(X, -4.1, -1.3) + 4.5)))
    rm2 = Rd / cc; rs = rm2 / ((2 - g) / (b - 2)) ** (1 / a)
    return M * m_abg(R_kpc / rs, a, b, g) / m_abg(Rd / rs, a, b, g)

# ------------------------------------------------------------------ halo-mass relations
LMG = np.arange(8.0, 13.5, 0.002)
def moster(lM):
    M1 = 10 ** 11.590; r = 10 ** lM / M1
    return np.log10(2 * 0.0351 * 10 ** lM / (r ** -1.376 + r ** 0.608))
def behroozi(lM):
    le, lM1, al, de, ga = -1.777, 11.514, -1.412, 3.508, 0.316
    def f(x): return -np.log10(10 ** (al * x) + 1) + de * (np.log10(1 + np.exp(x))) ** ga / (1 + np.exp(10 ** (-x)))
    return le + lM1 + f(lM - lM1) - f(0.0)
FHC = 0.76 * FB
def padman(lM):
    M = 10 ** lM; Rv = (3 * M / (4 * math.pi * DVIR * RHOC)) ** (1 / 3); vv = np.sqrt(GK * M / Rv)
    return np.log10(0.09 * FHC * M * (M / (1e11 / h)) ** -0.58 * np.exp(-(10 ** 1.56 / vv) ** 3))
READ = [(7.63e7, 2.0e10), (1.62e7, 0.83e10), (5.27e7, 1.2e10), (3.3e7, 1.13e10), (0.835e7, 1.26e10), (0.068e7, 0.068e10),
        (6.95e7, 2.4e10), (0.764e7, 0.63e10), (0.41e7, 0.17e10), (1.61e7, 0.58e10), (5.9e7, 2.1e10)]
_x = np.log10([r[0] for r in READ]) - 7; _y = np.log10([r[1] for r in READ])
RB, RA = np.polyfit(_x, _y, 1); RSIG = float(np.sqrt(np.mean((_y - RA - RB * _x) ** 2)))
REL = {"R1": dict(f=moster, sig=0.15, kind="200", inp="Ms"), "R2": dict(f=behroozi, sig=0.218, kind="vir", inp="Ms"),
       "R3": dict(f=None, sig=RSIG, kind="200", inp="Ms"), "R4": dict(f=padman, sig=0.25, kind="vir", inp="MHI")}
REL_F = {k: (v["f"](LMG) if v["f"] else None) for k, v in REL.items()}

ND = 4000
def draw_halo(rel, lx, rng, V):
    """log M_h draws for one object with input log M* (or log M_HI) = lx."""
    r = REL[rel]; sig = r["sig"] * V.get("sigfac", 1.0)
    if rel == "R3":
        return RA + RB * (lx - 7) + rng.normal(0, sig, ND)
    fM = REL_F[rel]
    w = 10 ** (V.get("hmf", -0.9) * (LMG - 10)) * np.exp(-0.5 * ((lx - fM) / sig) ** 2)
    cdf = np.cumsum(w); cdf /= cdf[-1]
    return np.interp(rng.random(ND), cdf, LMG)

def predict(obj, rel, prof, V, rng, halo_off=False):
    """returns log10 g draws (SI) at each radius of obj; obj: dict with R (kpc array), gbar (SI array), lMs, lMHI, rh."""
    r = REL[rel]
    lx = obj["lMs"] if r["inp"] == "Ms" else obj["lMHI"]
    lM = draw_halo(rel, lx, rng, V)
    c = 10 ** (logc_DM(lM, r["kind"], V.get("cnorm", 0.0)) + rng.normal(0, V.get("csc", 0.11), ND))
    X = obj["lMs"] - lM
    out = []
    for R, gb in zip(obj["R"], obj["gbar"]):
        Me = Mhalo_enc(R, lM, c, r["kind"], prof, X=X, rh=obj["rh"]) * V.get("mfac", 1.0)
        if halo_off: Me = Me * 0.0
        out.append(np.log10(gb + G * Me * MSUN / (R * KPC) ** 2))
    return np.array(out)            # (npts, ND)

# ------------------------------------------------------------------ objects: HUDs (HIW1 central chain)
Pm = dict(CENTRAL)
HOBJ = []
for hh in HUD:
    gN, R, Mb = hud_pred(hh, "N", "canonical", Pm)
    Ms = 0.77 * Pm["ml"] * hh["Lr"]; MHI = hh["MHI"]
    Vc = float(HT[hh["name"]]["Vc_central"])
    HOBJ.append(dict(name=hh["name"], R=np.array([R / KPC]), gbar=np.array([gN]), gobs=np.array([(Vc * 1e3) ** 2 / R]),
                     lMs=math.log10(Ms), lMHI=math.log10(MHI), lMb=math.log10(Mb), rh=hh["rh"], s=hh["s"]))

# ------------------------------------------------------------------ objects: SPARC (UDP1 R5 copy)
SP = {}
for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) < 19: continue
    try:
        nm = p[0]; D = float(p[2]); inc = float(p[5]); L36 = float(p[7]); Reff = float(p[9]); MHI = float(p[13]); Q = int(p[17])
    except ValueError:
        continue
    SP[nm] = dict(D=D, inc=inc, L36=L36, Reff=Reff, MHI=MHI, Q=Q)
SOBJ = {}
for nm, s in sorted(SP.items()):
    if s["Q"] >= 3 or s["inc"] < 30: continue
    fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
    if not os.path.exists(fn): continue
    a = np.loadtxt(fn, comments="#")
    if a.ndim < 2 or len(a) < 3: continue
    a = a[-3:]
    R = a[:, 0]; Vo = a[:, 1] * 1e3; eV = a[:, 2] * 1e3
    Vg, Vd, Vb = a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5] * 1e3
    gN = np.maximum((Vg * np.abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) / (R * KPC), 1e-16)
    Ms = 0.5 * s["L36"] * 1e9; Mb = Ms + 1.33 * s["MHI"] * 1e9
    sm = float(np.median((2 / LN10) * eV / Vo))
    SOBJ[nm] = dict(name=nm, R=R, gbar=gN, gobs=Vo ** 2 / (R * KPC), lMs=math.log10(Ms), lMHI=math.log10(max(s["MHI"], 1e-6) * 1e9),
                    lMb=math.log10(Mb), rh=max(s["Reff"], 0.05), s=math.sqrt(sm ** 2 + 0.10 ** 2))

# CDT1 matching on the canonical footing
def xr(o):
    rM = math.sqrt(G * 10 ** o["lMb"] * MSUN / A0["canonical"]); return float(np.mean(o["R"])) * KPC / rM
PAIRS = {}
for o in HOBJ:
    m = [s["name"] for s in SOBJ.values() if abs(s["lMb"] - o["lMb"]) <= 0.3 and abs(math.log10(xr(s) / xr(o))) <= 0.15]
    if m: PAIRS[o["name"]] = m
SMATCH = sorted(set(n for v in PAIRS.values() for n in v))
SOBJ_M = [SOBJ[n] for n in SMATCH]

# ------------------------------------------------------------------ law predictions (same code for every object)
def law_logg(o, law):
    gb = o["gbar"]
    if law == "N": return np.log10(gb)
    a0 = A0_MOND if law == "M" else A0[law]
    return np.log10(gl(gb / a0) * a0)
def delta_law(o, law): return float(np.mean(np.log10(o["gobs"]) - law_logg(o, law)))

# ------------------------------------------------------------------ statistics
NSIM = 20000
def grade(objs, pred_draws, ref, obs, seed):
    """pred_draws: list of (ND,) arrays of the per-object mean log g over its points (None for a law);
    ref: per-object reference log g; obs: per-object observed mean log g."""
    rng = np.random.default_rng(seed)
    n = len(objs); s = np.array([o["s"] for o in objs])
    D = obs - ref
    noise = rng.normal(0, 1, (NSIM, n)) * s[None, :]
    if pred_draws is None:
        sim = noise
        u = norm.cdf(D / s)
    else:
        PD = np.array(pred_draws) - ref[:, None]                       # (n, ND)
        ix = rng.integers(0, ND, (NSIM, n))
        sim = PD[np.arange(n)[None, :], ix] + noise
        u = np.array([np.mean(PD[i] + rng.normal(0, s[i], ND) <= D[i]) for i in range(n)])
    med = float(np.median(D)); simmed = np.median(sim, axis=1)
    p_low = float(np.mean(simmed <= med))
    z = (med - float(np.mean(simmed))) / float(np.std(simmed))
    ks = float(kstest(u, "uniform").pvalue)
    if p_low < 0.00135 and med < -0.10: w = "FAILS LOW"
    elif p_low > 0.99865 and med > 0.10: w = "FAILS HIGH"
    elif 0.025 <= p_low <= 0.975: w = "FITS"
    else: w = "NO VERDICT"
    return dict(median=med, p_low=p_low, z=z, ks_p=ks, word=w, n=n, sim_med_95=[float(np.percentile(simmed, 2.5)), float(np.percentile(simmed, 97.5))],
                u=u.tolist(), D=D.tolist())

def run_lcdm(objs, rel, prof, V, seed, halo_off=False, shift=0.0):
    rng = np.random.default_rng(seed)
    dr = [predict(o, rel, prof, V, rng, halo_off).mean(axis=0) for o in objs]     # mean over points of log g
    ref = np.array([np.median(d) for d in dr])
    obs = np.array([float(np.mean(np.log10(o["gobs"]))) for o in objs]) + shift
    return grade(objs, dr, ref, obs, seed + 1), dr, ref

def run_law(objs, law, seed, shift=0.0):
    ref = np.array([float(np.mean(law_logg(o, law))) for o in objs])
    obs = np.array([float(np.mean(np.log10(o["gobs"]))) for o in objs]) + shift
    return grade(objs, None, ref, obs, seed)

def fmt(r): return (f"median {r['median']:+.3f}  sim-median 95% [{r['sim_med_95'][0]:+.3f}, {r['sim_med_95'][1]:+.3f}]  "
                    f"p_low {r['p_low']:.4g}  z {r['z']:+.1f}  KS p {r['ks_p']:.2g}  -> {r['word']}  (n {r['n']})")

# ================================================================== main
P(f"LCU1 {'MUTATE (halo mass -> 0)' if MUT else ''}  HUD rows {len(HOBJ)}; SPARC R5 rows {len(SOBJ)}; "
  f"HUDs with matched SPARC {len(PAIRS)}; matched SPARC galaxies (union) {len(SMATCH)}")
P(f"R3 Read+2017 fit: log M200 = {RA:.3f} + {RB:.3f} (log M* - 7), rms {RSIG:.3f} dex (11 clean rows)")
P(f"HUD log M*: median {np.median([o['lMs'] for o in HOBJ]):.2f} [{min(o['lMs'] for o in HOBJ):.2f}, {max(o['lMs'] for o in HOBJ):.2f}];"
  f" log M_HI median {np.median([o['lMHI'] for o in HOBJ]):.2f}; R median {np.median([o['R'][0] for o in HOBJ]):.1f} kpc")
P(f"matched SPARC log M*: median {np.median([o['lMs'] for o in SOBJ_M]):.2f}; log M_b median {np.median([o['lMb'] for o in SOBJ_M]):.2f}")
RES = {"criteria_sha256": open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]}
SAMPLES = (("HUD", HOBJ), ("SPARC matched", SOBJ_M))
COMBOS = [(r, p) for r in ("R1", "R2", "R3", "R4") for p in ("NFW", "DC14")]

if MUT:
    P("\n== MUTATE: halo mass -> 0 ==")
    worst = 0.0
    for lab, objs in SAMPLES:
        lawN = np.array([delta_law(o, "N") for o in objs])
        for rel, prof in COMBOS:
            r, dr, ref = run_lcdm(objs, rel, prof, {}, 7, halo_off=True)
            d = float(np.max(np.abs(np.array(r["D"]) - lawN))); worst = max(worst, d)
            P(f"  {lab:14s} {rel}+{prof:5s} max |D_LCDM - D_N| = {d:.2e}; median {r['median']:+.4f}")
    hm = run_lcdm(HOBJ, "R1", "NFW", {}, 7, halo_off=True)[0]["median"]
    ok = worst < 1e-12 and abs(hm - 0.190) < 0.002
    P(f"MUTATE {'PASS' if ok else 'FAIL'}: worst {worst:.2e}; HUD R1+NFW median {hm:+.4f} (HIW1 Newton +0.190)")
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit()

# ---------------- known answers
P("\n== Known answers ==")
ka = {}
d1 = max(abs(delta_law(o, "canonical") - float(HT[o["name"]]["D_B_can_central"])) for o in HOBJ)
m1 = float(np.median([delta_law(o, "canonical") for o in HOBJ]))
ka["KA1"] = d1 < 2e-3 and abs(m1 + 0.647) < 0.002
P(f"KA1 HUD form B can. per row vs hiw1_table max |diff| {d1:.1e}; median {m1:+.4f} (HIW1 -0.647): {'PASS' if ka['KA1'] else 'FAIL'}")
hB = 0.7; Dv = 96.9; Mv = 1e12 / hB
Rv = (3 * Mv / (4 * math.pi * Dv * 277.5 * hB * hB)) ** (1 / 3); cv = 10 ** (1.025 - 0.097 * 0)
rr = np.linspace(0.01, 1, 20000) * Rv
vmax = float(np.max(np.sqrt(GK * Mv * fnfw(rr / (Rv / cv)) / fnfw(cv) / rr)))
vk = 2.8e-2 * (1e12) ** 0.316
ka["KA2"] = abs(vmax / vk - 1) < 0.07
P(f"KA2 NFW+DM14 V_max at M_vir 1e12/h: {vmax:.1f} km/s vs Klypin+2011 {vk:.1f} ({vmax / vk - 1:+.3f}): {'PASS' if ka['KA2'] else 'FAIL'}")
c = 10.0; xx = np.linspace(0.01, c, 200000)
r3 = float(np.max(np.sqrt(fnfw(xx) / xx / (fnfw(c) / c)))); an = math.sqrt(0.2162 * c / fnfw(c))
ka["KA3"] = abs(r3 / an - 1) < 0.005
P(f"KA3 NFW V_max/V200 at c 10: {r3:.4f} vs {an:.4f}: {'PASS' if ka['KA3'] else 'FAIL'}")
a_, b_, g_ = dc14_abg(np.array([-4.1]))
ka["KA4"] = abs(a_[0] - 1) < 0.15 and abs(b_[0] - 3) < 0.15 and abs(g_[0] - 1) < 0.15
P(f"KA4 DC14 at X -4.1: (alpha, beta, gamma) = ({a_[0]:.3f}, {b_[0]:.3f}, {g_[0]:.3f}): {'PASS' if ka['KA4'] else 'FAIL'}")
UT = {t["name"]: t for t in csv.DictReader(open(os.path.join(CL, "UDP1_udg_population_host_field", "udp1_table.csv")))}
d5 = max(abs(delta_law(o, "canonical") - float(UT[o["name"]]["D_B_can"])) for o in SOBJ_M)
ka["KA5"] = d5 < 1e-3
P(f"KA5 SPARC matched form B can. per galaxy vs udp1_table max |diff| {d5:.1e}: {'PASS' if ka['KA5'] else 'FAIL'}")
# KA6: synthetic HUD set drawn from R1+NFW itself
rng6 = np.random.default_rng(606)
syn = []
for o in HOBJ:
    d = predict(o, "R1", "NFW", {}, rng6).mean(axis=0)
    g = 10 ** (d[rng6.integers(ND)] + rng6.normal(0, o["s"]))
    syn.append(dict(o, gobs=np.array([g])))
k6 = run_lcdm(syn, "R1", "NFW", {}, 61)[0]
P(f"KA6 as frozen (one synthetic R1+NFW HUD set, seed 606): {fmt(k6)}: {'PASS' if k6['word'] == 'FITS' else 'FAIL'}")
ps6, nf6 = [], 0          # AMENDMENTS A1: 12 realisations
for sd in range(12):
    rr6 = np.random.default_rng(1000 + sd); syn = []
    for o in HOBJ:
        d = predict(o, "R1", "NFW", {}, rr6).mean(axis=0)
        syn.append(dict(o, gobs=np.array([10 ** (d[rr6.integers(ND)] + rr6.normal(0, o["s"]))])))
    r6 = run_lcdm(syn, "R1", "NFW", {}, 61 + sd)[0]; ps6.append(r6["p_low"]); nf6 += r6["word"] == "FITS"
ka["KA6"] = nf6 >= 10 and 0.30 <= float(np.mean(ps6)) <= 0.70
P(f"KA6 (A1) 12 synthetic realisations: {nf6} of 12 FITS, mean p_low {np.mean(ps6):.3f}: {'PASS' if ka['KA6'] else 'FAIL'}")
RES["known_answers"] = {k_: bool(v_) for k_, v_ in ka.items()}
RES["read17_fit"] = dict(a=RA, b=RB, rms=RSIG)

# ---------------- graded table
P("\n== Graded: every model on both samples ==")
TAB = {}
for lab, objs in SAMPLES:
    TAB[lab] = {}
    for law, nm in (("canonical", "form B canonical"), ("alt", "form B alt"), ("M", "MOND 1.2e-10"), ("N", "Newton")):
        r = run_law(objs, law, 11); TAB[lab][nm] = r
        P(f"  {lab:14s} {nm:18s} {fmt(r)}")
    for i, (rel, prof) in enumerate(COMBOS):
        r, dr, ref = run_lcdm(objs, rel, prof, {}, 100 + i); TAB[lab][f"LCDM {rel}+{prof}"] = r
        if lab == "HUD" and (rel, prof) == ("R1", "NFW"): PRIM = (dr, ref)
        P(f"  {lab:14s} LCDM {rel}+{prof:5s}     {fmt(r)}")
    r, _, _ = run_lcdm(objs, "R3", "cNFW", {}, 120); TAB[lab]["LCDM R3+coreNFW (reported)"] = r
    P(f"  {lab:14s} LCDM R3+coreNFW (rep.) {fmt(r)}")
P("")
WORDS = {}
for lab, _ in SAMPLES:
    lw = [TAB[lab][f"LCDM {r}+{p}"]["word"] for r, p in COMBOS]
    lc = lw[0] if len(set(lw)) == 1 else "NO VERDICT"
    bw = [TAB[lab]["form B canonical"]["word"], TAB[lab]["form B alt"]["word"]]
    bc = bw[0] if len(set(bw)) == 1 else "NO VERDICT"
    WORDS[lab] = dict(LCDM=lc, LCDM_all=dict(zip([f"{r}+{p}" for r, p in COMBOS], lw)), formB=bc,
                      MOND=TAB[lab]["MOND 1.2e-10"]["word"], Newton=TAB[lab]["Newton"]["word"])
    P(f"WORD [{lab}]: LCDM {lc} ({', '.join(f'{r}+{p} {w}' for (r, p), w in zip(COMBOS, lw))}); form B {bc}; "
      f"MOND {WORDS[lab]['MOND']}; Newton {WORDS[lab]['Newton']}")

# ---------------- FRAGILE
P("\n== FRAGILE (primary R1+NFW and form B canonical; one variant at a time) ==")
VARS = [("SHMR sigma x0.5", dict(sigfac=0.5)), ("SHMR sigma x2", dict(sigfac=2.0)), ("c scatter 0.16", dict(csc=0.16)),
        ("c norm -0.1", dict(cnorm=-0.1)), ("c norm +0.1", dict(cnorm=0.1)), ("HMF -0.8", dict(hmf=-0.8)),
        ("HMF -1.0", dict(hmf=-1.0)), ("halo x (1 - f_b)", dict(mfac=1 - FB)), ("HIW1 favourable corner +0.228 (HUD)", "shift")]
FR = {}
for lab, objs in SAMPLES:
    base = TAB[lab]["LCDM R1+NFW"]["word"]; bB = TAB[lab]["form B canonical"]["word"]; flips = []; bfl = []
    for nm, V in VARS:
        if V == "shift":
            if lab != "HUD": continue
            r = run_lcdm(objs, "R1", "NFW", {}, 100, shift=0.228)[0]
            rb = run_law(objs, "canonical", 11, shift=0.228)
            P(f"  {lab:14s} {nm:36s} LCDM {r['median']:+.3f} {r['word']:11s} | form B can. {rb['median']:+.3f} {rb['word']}")
            if rb["word"] != bB: bfl.append(nm)
        else:
            r = run_lcdm(objs, "R1", "NFW", V, 100)[0]
            P(f"  {lab:14s} {nm:36s} LCDM {r['median']:+.3f} {r['word']}")
        if r["word"] != base: flips.append(f"{nm} -> {r['word']}")
    for sg in (0.15, 0.40):
        REL["R4"]["sig"] = sg
        r = run_lcdm(objs, "R4", "NFW", {}, 106)[0]
        P(f"  {lab:14s} R4 sigma_HI {sg:.2f} (R4+NFW)              LCDM {r['median']:+.3f} {r['word']}")
    REL["R4"]["sig"] = 0.25
    FR[lab] = dict(LCDM_primary_flips=flips, formB_flips=bfl)
    P(f"  {lab}: R1+NFW {base}" + (f" FRAGILE: {'; '.join(flips)}" if flips else " (no single flip)")
      + f"; form B can. {bB}" + (f" FRAGILE: {'; '.join(bfl)}" if bfl else " (no single flip)"))

# ---------------- what the HUDs would need (R1, NFW, median c)
P("\n== What halo the HUDs would need (R1 Moster, NFW, DM14) ==")
rngN = np.random.default_rng(909)
need = []; ABOVE = []; CLOW = []
for o, dr in zip(HOBJ, PRIM[0]):
    R = o["R"][0]; gb = o["gbar"][0]; go = o["gobs"][0]
    lMd = draw_halo("R1", o["lMs"], rngN, {}); lMmed = float(np.median(lMd))
    def gpred(lM, c): return gb + G * 10 ** lM * fnfw(R / (RDelta(10 ** lM, 200) / c)) / fnfw(c) * MSUN / (R * KPC) ** 2
    if gb >= go:
        Mneed = None; pM = None
    else:
        fM = lambda lM: math.log10(gpred(lM, 10 ** logc_DM(lM, "200"))) - math.log10(go)
        Mneed = brentq(fM, 4.0, 14.0) if fM(14.0) > 0 else 14.0; pM = float(np.mean(lMd <= Mneed))
    fc = lambda lc: math.log10(gpred(lMmed, 10 ** lc)) - math.log10(go)
    if gb >= go or fc(0.0) > 0:
        cneed = None; pc = None
        if gb < go: CLOW.append(o["name"])
    elif fc(2.0) < 0: cneed = None; pc = None; ABOVE.append(o["name"])     # A2: above even at c = 100
    else:
        cneed = 10 ** brentq(fc, 0.0, 2.0); pc = float(norm.cdf((math.log10(cneed) - logc_DM(lMmed, "200")) / 0.11))
    need.append(dict(name=o["name"], lMs=o["lMs"], lMh_med=lMmed, lMh_need=Mneed, pct_M=pM,
                     c_med=10 ** logc_DM(lMmed, "200"), c_need=cneed, pct_c=pc))
mn = [x for x in need if x["lMh_need"] is not None]
P(f"  baryons alone >= g_obs (need no halo): {sum(1 for x in need if x['lMh_need'] is None)} of {len(need)}")
P(f"  median log M_h (R1 median draw) {np.median([x['lMh_med'] for x in need]):.2f}; needed log M200 at median c: median "
  f"{np.median([x['lMh_need'] for x in mn]):.2f} [{np.percentile([x['lMh_need'] for x in mn], 16):.2f}, {np.percentile([x['lMh_need'] for x in mn], 84):.2f}]")
P(f"  needed mass deficit: median {np.median([x['lMh_med'] - x['lMh_need'] for x in mn]):.2f} dex below the abundance-matched halo")
P(f"  percentile of the needed M_h under R1's P(M_h | M*): median {np.median([x['pct_M'] for x in mn]):.2e}; "
  f"rows with percentile 0 in {ND} draws: {sum(1 for x in mn if x['pct_M'] == 0)}")
nc = [x for x in need if x["c_need"] is not None]
P(f"  needed c: even c = 1 too massive for {len(CLOW)} rows; above LCDM even at c = 100 for {len(ABOVE)} rows {ABOVE[:6]}")
P(f"  needed c at the R1 median halo: reachable for {len(nc)} of {len(need)} (c in [1, 100]); median c_need "
  f"{np.median([x['c_need'] for x in nc]) if nc else float('nan'):.2f} vs c_med {np.median([x['c_med'] for x in need]):.1f}; "
  f"median percentile {np.median([x['pct_c'] for x in nc]) if nc else float('nan'):.2e}")
u = np.array(TAB["HUD"]["LCDM R1+NFW"]["u"]); k = int(np.sum(u < 0.05))
pb = float(binom.sf(k - 1, len(u), 0.05))
P(f"  PIT tail: {k} of {len(u)} HUDs below LCDM's own 5 % tail (expected {0.05 * len(u):.1f}); binomial P(>= {k}) = {pb:.2e}")
uB = np.array(TAB["HUD"]["form B canonical"]["u"]); kB = int(np.sum(uB < 0.05))
P(f"  same for form B canonical: {kB} of {len(uB)}; binomial P = {binom.sf(kB - 1, len(uB), 0.05):.2e}")
for lab in ("HUD", "SPARC matched"):
    for nm in ("LCDM R1+NFW", "LCDM R1+DC14", "form B canonical"):
        uu = np.array(TAB[lab][nm]["u"])
        P(f"  {lab:14s} {nm:18s} PIT fractions u<0.05 {np.mean(uu < 0.05):.2f}, u>0.95 {np.mean(uu > 0.95):.2f}, median u {np.median(uu):.3f}")
RES["need"] = dict(n_no_halo=sum(1 for x in need if x["lMh_need"] is None),
                   lMh_med=float(np.median([x['lMh_med'] for x in need])), lMh_need_med=float(np.median([x['lMh_need'] for x in mn])),
                   pct_M_med=float(np.median([x['pct_M'] for x in mn])), n_c_reachable=len(nc),
                   pct_c_med=float(np.median([x['pct_c'] for x in nc])) if nc else None, pit_tail_k=k, pit_tail_binomP=pb)

# ---------------- CDT1-style pair difference
P("\n== CDT1-style matched pair difference (HUD minus median of its matched SPARC rows) ==")
SD = {}
for nm in ("form B canonical", "LCDM R1+NFW", "LCDM R1+DC14", "LCDM R3+NFW", "Newton", "MOND 1.2e-10"):
    DH = dict(zip([o["name"] for o in HOBJ], TAB["HUD"][nm]["D"])); DS = dict(zip(SMATCH, TAB["SPARC matched"][nm]["D"]))
    pr = [(DH[hn], float(np.median([DS[s] for s in ss]))) for hn, ss in PAIRS.items()]
    hmed = float(np.median([p[0] for p in pr])); smed = float(np.median([p[1] for p in pr]))
    SD[nm] = dict(hud=hmed, sparc=smed, diff=hmed - smed)
    P(f"  {nm:18s} HUD {hmed:+.3f}  matched SPARC {smed:+.3f}  difference {hmed - smed:+.3f}  (pairs {len(pr)})")
RES["pair_diff"] = SD

# ---------------- outputs
RES["table"] = {lab: {k: {kk: v for kk, v in r.items() if kk not in ("u", "D")} for k, r in T.items()} for lab, T in TAB.items()}
RES["words"] = WORDS; RES["fragile"] = FR; RES["n"] = dict(hud=len(HOBJ), sparc_matched=len(SMATCH), hud_paired=len(PAIRS))
with open(os.path.join(HERE, "lcu1_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    cols = ["form B canonical", "form B alt", "MOND 1.2e-10", "Newton"] + [f"LCDM {r}+{p}" for r, p in COMBOS]
    w.writerow(["name", "sample", "log_Ms", "log_MHI", "log_Mb", "R_kpc"] + [f"D[{c_}]" for c_ in cols] + ["u_R1NFW", "lMh_need_R1NFW"])
    nd = {x["name"]: x for x in need}
    for lab, objs in SAMPLES:
        for i, o in enumerate(objs):
            row = [o["name"], lab, f"{o['lMs']:.3f}", f"{o['lMHI']:.3f}", f"{o['lMb']:.3f}", f"{float(np.mean(o['R'])):.2f}"]
            row += [f"{TAB[lab][c_]['D'][i]:+.4f}" for c_ in cols] + [f"{TAB[lab]['LCDM R1+NFW']['u'][i]:.4f}"]
            x = nd.get(o["name"]) if lab == "HUD" else None
            row.append(f"{x['lMh_need']:.3f}" if x and x["lMh_need"] is not None else "")
            w.writerow(row)
RES["runtime_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda o_: o_.item() if hasattr(o_, "item") else str(o_))
P(f"\nruntime {time.time() - T0:.0f} s.  Adopts nothing.  kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

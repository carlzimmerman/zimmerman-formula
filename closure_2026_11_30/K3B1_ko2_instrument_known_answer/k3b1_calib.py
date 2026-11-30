#!/usr/bin/env python3
"""K3B1 route (i): calibration of KO2's instrument with independent noise realisations (CRITERIA.md section 4).

KO2's own columns, class rule, design, solve, jackknife and ratio are COPIED from
closure_2026_11_09/KO2_kids_own_field_by_type/ko2.py (functions own_cells / band_kernel / class_of / design("primary") /
jk / ratio_stat), working directly in the 15-dimensional primary design space. Neighbour columns are read from KO2's cache
as rebuilt by RKB1 (230 Mpc float32 -> primary; 115 Mpc float64 -> B1).

Run:  KO2_CACHE=<cache dir> python3 -I -B k3b1_calib.py [--mutate]   -> k3b1_calib.json / .out  (twins: _MUTATE)
Sign convention for every generator: s = 1 - 2 * rng.integers(0, 2, size), rng = numpy.random.default_rng(seed).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
import json, math, time
import numpy as np
from scipy import sparse

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
KO2J = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type", "ko2.json")
RKBJ = os.path.join(REPO, "closure_2026_11_30", "RKB1_rgk1_brackets_and_kernel", "rkb1_ko2B_A_c.json")
CACHE = os.environ.get("KO2_CACHE", "")
if not CACHE:
    sys.exit("set KO2_CACHE")
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
T0 = time.time()
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ------------------------------------------------------------------ constants and law (copied from ko2.py)
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt"); NF = 2
NPAT = 50; NB = 13; S_SYS = 0.05
K = 500
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def glaw(g, a0): return nu(g / a0) * g
def Qf(g, a0): return g / 2 + np.sqrt(g) / 2 * np.sqrt(g + 4 * a0) + 2 * a0 * np.arcsinh(np.sqrt(g / (4 * a0)))

ln = np.load(os.path.join(DATA, "lr_lenses.npz"))
PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WW, EDGES, WG = PL["WW"][:, :NB], PL["gbar_edges"], PL["WG"][:, :NB]
WX = np.load(os.path.join(DATA, "cfg116_perlens.npz"))["WX"][:, :NB]
patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
NL = len(ln["ra"]); typ = ln["typ"]; logMs = ln["logM"]; Mg = ln["Mgal"] * Msun
e0 = EDGES[0]; e13 = EDGES[13]
XG, WGL = np.polynomial.legendre.leggauss(24)
R3 = (3.0 * Mpc) ** 2
def band_kernel(g, B, a0):
    if B == 0:
        return g * Qf(e13, a0) / e13
    g1 = EDGES[{1: 7, 2: 4, 3: 0}[B]]; g2 = EDGES[{1: 13, 2: 7, 3: 4}[B]]
    inb = glaw(g, a0) - g * Qf(g2, a0) / g2
    beyond = g * (Qf(g1, a0) / g1 - Qf(g2, a0) / g2)
    return np.where(g >= g2, 0.0, np.where(g >= g1, inb, beyond))
def own_cells(Mg_all, CHO=20000):
    n = len(Mg_all); own = np.zeros((n, NB, 4, NF)); law = np.zeros((n, NB, NF))
    for c0 in range(0, n, CHO):
        Mg_arr = Mg_all[c0:c0 + CHO]; sl = slice(c0, c0 + CHO)
        for b in range(NB):
            t_lo = G * Mg_arr / EDGES[b + 1]; t_hi = np.minimum(G * Mg_arr / EDGES[b], R3); ok = t_hi > t_lo
            t = t_lo[:, None] + (t_hi - t_lo)[:, None] * (XG[None, :] + 1) / 2
            g = G * Mg_arr[:, None] / t
            for fi, f in enumerate(FOOT):
                for B in range(4):
                    own[sl, b, B, fi] = np.where(ok, (band_kernel(g, B, A0[f]) * WGL[None, :]).sum(1) / 2, 0.0)
                law[sl, b, fi] = np.where(ok, (glaw(g, A0[f]) * WGL[None, :]).sum(1) / 2, 0.0)
    return own, law
OWN, LAW1 = own_cells(Mg)
KO2 = json.load(open(KO2J)); RKB = json.load(open(RKBJ))
THR = {0: KO2["thresholds"]["late"], 1: KO2["thresholds"]["early"]}
CLS = 2 * typ + (logMs >= np.where(typ == 1, THR[1], THR[0])).astype(np.int64)   # lenses: no giants (log M* < 11)
CLS_NAMES = ["late-low", "late-high", "early-low", "early-high", "giant"]
assert all(int((CLS == c).sum()) == KO2["classes"]["lenses"][CLS_NAMES[c]] for c in range(4))
P(f"K3B1 route (i){' MUTATE' if MUT else ''}: lenses {NL:,}; K = {K} realisations per generator  [{time.time() - T0:.0f} s]")

# ------------------------------------------------------------------ the primary design in base-column space (copied)
NBASE = 41
def own_col(c, B): return 4 * c + B
def nb_col(g, B): return 16 + 5 * g + B
cols, NAMES = [], []
for c in range(5):
    o = c < 4
    for nm, ent in (("centre", ([own_col(c, 0)] if o else []) + [nb_col(c, 0)]),
                    ("inner", ([own_col(c, 1)] if o else []) + [nb_col(c, 1)]),
                    ("ext", ([own_col(c, 2), own_col(c, 3)] if o else []) + [nb_col(c, 2), nb_col(c, 3), nb_col(c, 4)])):
        v = np.zeros(NBASE); v[ent] = 1.0; cols.append(v); NAMES.append((c, nm))
T = np.array(cols).T                                   # (41, 15)
NP_ = 15
IX = {nm: i for i, nm in enumerate(NAMES)}
def jk(xl, axis=0, twin=False):
    xl = np.asarray(xl); dev2 = ((xl - xl.mean(axis, keepdims=True)) ** 2).sum(axis)
    return np.sqrt(dev2 / NPAT) if twin else np.sqrt((NPAT - 1) / NPAT * dev2)
WCL = {}
for fi in range(NF):
    w = np.array([float((WW[CLS == c] * LAW1[CLS == c, :, fi] ** 2).sum()) for c in range(4)])
    WCL[fi] = {0: w[:2] / w[:2].sum(), 1: w[2:] / w[2:].sum()}

oh = sparse.csr_matrix((np.ones(NL), (patch, np.arange(NL))), shape=(NPAT, NL))
pidx = [np.where(patch == p)[0] for p in range(NPAT)]

def xfile(fi, design):
    f = FOOT[fi]
    if design == "primary":
        return np.memmap(os.path.join(CACHE, f"ko2_X230_{f}.f32"), dtype=np.float32, mode="r", shape=(NL, NB, 25))
    return np.memmap(os.path.join(CACHE, f"ko2_X115_{f}.f64"), dtype=np.float64, mode="r", shape=(NL, NB, 25))

def build(fi, design, CH=5000):
    """per-patch N (50,15,15), data v (50,15), per lens-bin WX contributions C (NL,13,15), and xT kept? no: returns a pass function."""
    X = xfile(fi, design)
    N = np.zeros((NPAT, NP_, NP_)); v = np.zeros((NPAT, NP_)); C = np.zeros((NL, NB, NP_))
    for c0 in range(0, NL, CH):
        ids = np.arange(c0, min(c0 + CH, NL)); n = len(ids)
        x = np.zeros((n, NB, NBASE)); own = OWN[ids, :, :, fi]; cl = CLS[ids]
        for c in range(4):
            m = cl == c
            x[m, :, 4 * c:4 * c + 4] = own[m]
        x[:, :, 16:] = np.asarray(X[c0:c0 + n], dtype=np.float64)
        xT = x @ T
        ww = WW[ids]; msk = ww > 0
        Z = np.einsum("nb,nbk,nbl->nkl", ww, xT, xT, optimize=True)
        ohc = oh[:, ids]
        N += (ohc @ Z.reshape(n, -1)).reshape(NPAT, NP_, NP_)
        v += ohc @ np.einsum("nb,nbk->nk", 4 * G * WG[ids] * msk, xT)
        C[ids] = (4 * G * WX[ids] * msk)[:, :, None] * xT
    return N, v, C

def residual_contrib(fi, design, a, CH=5000):
    X = xfile(fi, design); R = np.zeros((NL, NP_))
    for c0 in range(0, NL, CH):
        ids = np.arange(c0, min(c0 + CH, NL)); n = len(ids)
        x = np.zeros((n, NB, NBASE)); own = OWN[ids, :, :, fi]; cl = CLS[ids]
        for c in range(4):
            m = cl == c
            x[m, :, 4 * c:4 * c + 4] = own[m]
        x[:, :, 16:] = np.asarray(X[c0:c0 + n], dtype=np.float64)
        xT = x @ T
        ww = WW[ids]; msk = ww > 0
        r = 4 * G * WG[ids] * msk - ww * (xT @ a)
        R[ids] = np.einsum("nb,nbk->nk", r, xT)
    return R

class Solver:
    def __init__(self, N):
        Nt = N.sum(0)
        def inv(M):
            sc = 1 / np.sqrt(np.diag(M)); return sc[:, None] * np.linalg.inv(M * sc[:, None] * sc[None, :]) * sc[None, :]
        self.Mi = inv(Nt); self.Mip = np.array([inv(Nt - N[p]) for p in range(NPAT)])
    def __call__(self, V):
        """V (..., 50, 15) per-patch vectors -> a (..., 15), al (..., 50, 15)."""
        Vt = V.sum(-2)
        a = Vt @ self.Mi.T
        al = np.einsum("pkl,...pl->...pk", self.Mip, Vt[..., None, :] - V)
        return a, al

def ratio(a, al, fi, t):
    """R(t) and jackknife samples; a (..., 15), al (..., 50, 15)."""
    W = WCL[fi][t]; cs = (2 * t, 2 * t + 1)
    ie = [IX[(c, "ext")] for c in cs]; ii = [IX[(c, "inner")] for c in cs]
    num = a[..., ie] @ W; den = a[..., ii] @ W
    numl = al[..., ie] @ W; denl = al[..., ii] @ W
    return num / den, numl / denl

def signs(seed, size):
    return (1 - 2 * np.random.default_rng(seed).integers(0, 2, size)).astype(np.float64)

def gen_V(kind, C, Cres=None, vdata=None):
    """(K, 50, 15) noise vectors for generator kind."""
    V = np.zeros((K, NPAT, NP_))
    if kind in ("G1", "GR", "TW2"):
        base = Cres if kind == "GR" else C.sum(1)                 # (NL, 15)
        seed0 = 340000 if kind == "GR" else 310000
        for k0 in range(0, K, 100):
            S = np.array([signs(seed0 + k, NL) for k in range(k0, min(k0 + 100, K))])    # (<=100, NL)
            for p in range(NPAT):
                V[k0:k0 + len(S), p] = S[:, pidx[p]] @ base[pidx[p]]
            del S
        if kind == "TW2":
            V += vdata[None]
    elif kind == "G2":
        perm2 = np.concatenate([(pidx[p][:, None] * NB + np.arange(NB)[None, :]).ravel() for p in range(NPAT)])
        bnd = np.concatenate([[0], np.cumsum([len(pidx[p]) * NB for p in range(NPAT)])])
        C2s = C.reshape(NL * NB, NP_)[perm2]
        for k in range(K):
            s = signs(320000 + k, (NL, NB)).ravel()[perm2]
            for p in range(NPAT):
                V[k, p] = s[bnd[p]:bnd[p + 1]] @ C2s[bnd[p]:bnd[p + 1]]
        del C2s
    elif kind == "G3":
        Cp = np.array([C[pidx[p]].sum((0, 1)) for p in range(NPAT)])   # (50, 15)
        for k in range(K):
            V[k] = signs(330000 + k, NPAT)[:, None] * Cp
    return V

def plants(fi, design):
    f = FOOT[fi]
    A1 = np.ones(NP_)
    A3 = np.array([0.0 if (nm[0] in (0, 1) and nm[1] == "ext") else 1.0 for nm in NAMES])
    A2 = np.ones(NP_)
    if design == "primary":
        pc = {**RKB["foot"][f]["primary"]["noiseless"]["late"]["per_class"], **RKB["foot"][f]["primary"]["noiseless"]["early"]["per_class"]}
        for c in range(4):
            A2[IX[(c, "ext")]] = pc[CLS_NAMES[c]]
        A2[IX[(4, "ext")]] = RKB["foot"][f]["primary"]["noiseless"]["early"]["R"]
    else:
        nl = RKB["foot"][f]["B1 window 115"]["noiseless"]
        for c in range(4):
            A2[IX[(c, "ext")]] = nl["late" if c < 2 else "early"]["R"]
        A2[IX[(4, "ext")]] = nl["early"]["R"]
    return {"PL1": A1, "PL2": A2, "PL3": A3}

TYPN = {0: "late", 1: "early"}
DKEY = {"primary": "primary", "B1": "B1 window 115"}
RES = dict(lane="K3B1", route="i", criteria_sha256="1138f6acff30fa2e2a6289fd24ab395186d08647928e7426b7d1e76c1f56c5df", K=K, foot={})
for fi, f in enumerate(FOOT):
    RES["foot"][f] = {}
    for design in ("primary", "B1"):
        if MUT and not (fi == 0 and design == "primary"):
            continue
        P(f"\n================ {f} / {design}")
        N, vdata, C = build(fi, design)
        sol = Solver(N)
        a_d, al_d = sol(vdata)
        s_d = jk(al_d)
        ref = KO2["foot"][f]["fits"][DKEY[design]]
        dev = max(float(np.max(np.abs(a_d - np.array(ref["a"])) / np.abs(np.array(ref["a"])))),
                  float(np.max(np.abs(s_d - np.array(ref["s"])) / np.array(ref["s"]))))
        for t in (0, 1):
            R, Rl = ratio(a_d, al_d, fi, t)
            dev = max(dev, abs(R / ref["R"][TYPN[t]]["R"] - 1), abs(jk(Rl) / ref["R"][TYPN[t]]["s_jk"] - 1))
        D = RES["foot"][f][design] = {}
        if not MUT:
            check(f"KA-K1 {f} {design}: copied build reproduces ko2.json's data fit (a, s, R, s_jk) to 1e-9 relative", dev < 1e-9, f"max relative deviation {dev:.1e}")
        # KA-K2: KO2's KA-3b with the measured WX
        vX = np.array([C[pidx[p]].sum((0, 1)) for p in range(NPAT)])
        aX, alX = sol(vX); sX = jk(alX); zX = aX / sX
        D["measured_WX_pulls"] = zX.tolist(); D["measured_WX_maxpull"] = float(np.max(np.abs(zX)))
        if design == "primary" and not MUT:
            mp = KO2["foot"][f]["plants"]
            okk = all(abs(mp[pn]["max_pull"] - float(np.max(np.abs(zX)))) < 1e-4 for pn in ("law everywhere", "late truncated"))
            check(f"KA-K2 {f}: KO2's KA-3b max pull reproduced to 1e-4", okk, f"{np.max(np.abs(zX)):.4f} (amplitude {NAMES[int(np.argmax(np.abs(zX)))]}) vs ko2.json {mp['law everywhere']['max_pull']:.4f}")
        PLN = plants(fi, design)
        D["plants"] = {pn: {"A": A.tolist(), "R": {TYPN[t]: float(ratio(A, np.tile(A, (NPAT, 1)), fi, t)[0]) for t in (0, 1)}} for pn, A in PLN.items()}
        gens = ["TW2"] if MUT else ["G1", "G2", "G3", "GR"]
        Cres = residual_contrib(fi, design, a_d) if "GR" in gens else None
        D["gen"] = {}
        for gname in gens:
            V = gen_V(gname, C, Cres=Cres, vdata=vdata)
            an, aln = sol(V)                                          # noise-only fits
            if gname == "G1" and not MUT:
                # KA-K3: explicit plant-and-recover on three seeds, both plants, equals plant + noise fit
                kdev = 0.0
                for k in range(3):
                    for pn, A in PLN.items():
                        vpl = np.einsum("pkl,l->pk", N, A) + V[k]
                        ap, alp = sol(vpl)
                        sk = jk(aln[k])
                        kdev = max(kdev, float(np.max(np.abs(ap - (A + an[k])) / sk)), float(np.max(np.abs(alp - (A + aln[k])) / sk)))
                check(f"KA-K3 {f} {design}: plant-and-recover equals plant + noise fit to 1e-10 of s", kdev < 1e-10, f"max {kdev:.1e} of s")
            sn = jk(aln, axis=1)                                      # (K, 15)
            z = an / sn
            g = D["gen"][gname] = {}
            g["z_mean"] = z.mean(0).tolist(); g["z_sd"] = z.std(0, ddof=1).tolist()
            mz = np.max(np.abs(z), 1)
            g["frac_max_over_3"] = float(np.mean(mz > 3)); g["maxpull_p99"] = float(np.quantile(mz, 0.99))
            g["maxpull_quantiles"] = {q: float(np.quantile(mz, q)) for q in (0.5, 0.9, 0.95, 0.99)}
            g["frac_maxpull_ge_measured_WX"] = float(np.mean(mz >= D["measured_WX_maxpull"]))
            if MUT:
                # TW1: jackknife without the (N - 1) factor (on G1 noise; computed here from TW2's run is wrong: TW1 uses G1 below)
                pass
            g["R"] = {}
            for pn, A in PLN.items():
                g["R"][pn] = {}
                for t in (0, 1):
                    Rr, Rl = ratio(A + an, A[None, None, :] + aln, fi, t)
                    sR = jk(Rl, axis=1); Rpl = D["plants"][pn]["R"][TYPN[t]]
                    zR = (Rr - Rpl) / sR
                    g["R"][pn][TYPN[t]] = dict(R_pl=Rpl, bias=float(np.mean(Rr - Rpl)), med_s=float(np.median(sR)),
                                               z_mean=float(np.mean(zR)), z_sd=float(np.std(zR, ddof=1)),
                                               frac_R_ge_data=float(np.mean(Rr >= KO2["foot"][f]["fits"][DKEY[design]]["R"][TYPN[t]]["R"])))
            P(f"  {gname}: amplitude z mean range [{min(g['z_mean']):+.3f}, {max(g['z_mean']):+.3f}], sd range [{min(g['z_sd']):.3f}, {max(g['z_sd']):.3f}]; "
              f"P(max|z| > 3) {g['frac_max_over_3']:.3f}; max|z| p99 {g['maxpull_p99']:.3f}")
            for pn in PLN:
                for t in (0, 1):
                    r = g["R"][pn][TYPN[t]]
                    P(f"      {pn} {TYPN[t]:5s}: R_pl {r['R_pl']:.4f}  bias {r['bias']:+.4f} (median s {r['med_s']:.4f})  z mean {r['z_mean']:+.3f} sd {r['z_sd']:.3f}  P(R >= data) {r['frac_R_ge_data']:.3f}")
            if MUT and gname == "TW2":
                c1 = all(abs(x) <= 0.15 for x in g["z_mean"])
                check("TW2 (signal left in the noise) must FAIL C1", not c1, f"C1 {'passes (twin does not bite)' if c1 else 'fails (twin bites)'}; max |mean z| {max(abs(x) for x in g['z_mean']):.2f}")
                # TW1 on G1 noise: jackknife without (N - 1)
                V1 = gen_V("G1", C); an1, aln1 = sol(V1)
                z1 = an1 / jk(aln1, axis=1, twin=True)
                sd1 = z1.std(0, ddof=1)
                c2 = all(0.8 <= x <= 1.2 for x in sd1)
                check("TW1 (jackknife without the N - 1 factor) must FAIL C2", not c2, f"C2 {'passes (twin does not bite)' if c2 else 'fails (twin bites)'}; pull sd range [{sd1.min():.2f}, {sd1.max():.2f}]")
                RES["foot"][f][design]["TW1_sd"] = sd1.tolist()
            del V, an, aln
        del C
        P(f"  [{time.time() - T0:.0f} s]")

# ------------------------------------------------------------------ gates, instrument verdict inputs, d_cal (not in the twin run)
if not MUT:
    GATES = {}
    for fi, f in enumerate(FOOT):
        GATES[f] = {"early_fail": [], "other_fail": []}
        for design in ("primary", "B1"):
            D = RES["foot"][f][design]
            for gname in ("G1", "G2"):
                g = D["gen"][gname]
                for k, nm in enumerate(NAMES):
                    who = "early" if nm[0] in (2, 3) else "other"
                    if abs(g["z_mean"][k]) > 0.15: GATES[f][f"{who}_fail"].append(f"C1 {design} {gname} {nm}")
                    if not (0.8 <= g["z_sd"][k] <= 1.2): GATES[f][f"{who}_fail"].append(f"C2 {design} {gname} {nm}")
                for pn in ("PL1", "PL2", "PL3"):
                    for t in (0, 1):
                        r = g["R"][pn][TYPN[t]]; who = "early" if t == 1 else "other"
                        if abs(r["bias"]) > 0.20 * r["med_s"]: GATES[f][f"{who}_fail"].append(f"C1-R {design} {gname} {pn} {TYPN[t]}")
                        if not (0.8 <= r["z_sd"] <= 1.2): GATES[f][f"{who}_fail"].append(f"C2-R {design} {gname} {pn} {TYPN[t]}")
                if g["frac_max_over_3"] > 0.12: GATES[f]["other_fail"].append(f"C3 {design} {gname}")
        c4 = RES["foot"][f]["primary"]["measured_WX_maxpull"] <= RES["foot"][f]["primary"]["gen"]["G1"]["maxpull_p99"]
        if not c4: GATES[f]["other_fail"].append("C4")
        GATES[f]["C4"] = dict(measured=RES["foot"][f]["primary"]["measured_WX_maxpull"], p99=RES["foot"][f]["primary"]["gen"]["G1"]["maxpull_p99"],
                              frac_G1_ge_measured=RES["foot"][f]["primary"]["gen"]["G1"]["frac_maxpull_ge_measured_WX"], pass_=bool(c4))
        P(f"\n{f}: route (i) gate failures touching early quantities: {GATES[f]['early_fail'] or 'none'}; other: {GATES[f]['other_fail'] or 'none'}")
        P(f"  C4: measured-WX max|z| {GATES[f]['C4']['measured']:.4f} vs G1 p99 {GATES[f]['C4']['p99']:.4f} -> {'PASS' if c4 else 'FAIL'}")
        # d_cal per design and type (section 7)
        GATES[f]["d_cal"] = {}
        for design in ("primary", "B1"):
            D = RES["foot"][f][design]; ref = KO2["foot"][f]["fits"][DKEY[design]]
            GATES[f]["d_cal"][design] = {}
            for t in (0, 1):
                tn = TYPN[t]
                kap = max(1.0, D["gen"]["G1"]["R"]["PL2"][tn]["z_sd"], D["gen"]["G2"]["R"]["PL2"][tn]["z_sd"])
                b = max(0.0, D["gen"]["G1"]["R"]["PL2"][tn]["bias"], D["gen"]["G2"]["R"]["PL2"][tn]["bias"])
                RA = RKB["foot"][f][DKEY[design] if design == "B1" else "primary"]["noiseless"][tn]["R"]
                Rd, sj = ref["R"][tn]["R"], ref["R"][tn]["s_jk"]
                st = math.sqrt((kap * sj) ** 2 + S_SYS ** 2)
                dc = (Rd - RA - b) / st
                d0 = (Rd - RA) / math.sqrt(sj ** 2 + S_SYS ** 2)
                w = "LAYOUT MISSES (data above)" if dc > 2 else ("LAYOUT MISSES (data below)" if dc < -2 else "LAYOUT CONSISTENT")
                GATES[f]["d_cal"][design][tn] = dict(R_data=Rd, s_jk=sj, R_A=RA, kappa=kap, b=b, s_cal=st, d_cal=dc, d_uncal=d0, word=w)
                P(f"  d_cal {design:7s} {tn:5s}: R_data {Rd:.4f} s_jk {sj:.4f} R_A {RA:.4f} kappa {kap:.3f} b {b:+.4f} -> s {st:.4f}, d_cal {dc:+.3f} (uncalibrated {d0:+.3f}) -> {w}")
    RES["gates"] = GATES
RES["checks"] = CHK
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o
P(f"\nchecks: {sum(CHK.values())} of {len(CHK)} pass  [{time.time() - T0:.0f} s]")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
json.dump(clean(RES), open(os.path.join(HERE, f"k3b1_calib{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"k3b1_calib{TAG}.out"), "w").write("\n".join(OUT) + "\n")

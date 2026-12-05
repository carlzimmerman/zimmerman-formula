#!/usr/bin/env python3
"""sparc_efe_vs_tides.py: do outer SPARC rotation-curve residuals follow the uniform external field (M/D^2) or tides (M R/D^3)?

POST HOC and information only (the SPARC environment question has been looked at before, by the same authors of this
script's criteria). Criteria: FROZEN_CRITERIA.md; departures: DEPARTURES.md. kappa = 1/2 is FITTED; footings never pooled.

Inputs (local files, passed as arguments; nothing is downloaded; README.md says where each public file comes from):
  --rotmod-dir   SPARC *_rotmod.dat files           --sparc-table  SPARC master table (Lelli+2016 .mrt)
  --sparc-pos    SPARC positions (VizieR J/AJ/152/157 table1, tsv)
  --kt-galaxies  Kourkchi & Tully 2017 table 3 (tsv) --kt-groups    Kourkchi & Tully 2017 table 2 (tsv)
  --chae         Chae+2021 Table 3 (csv: galaxy, log_eN_maxclu, e_log_eN_maxclu, log_eN_noclu, e_log_eN_noclu)
  --out          output folder
Modes: --mode inventory (cut flow and regressor collinearity; no residual is formed)
       --mode ka        (known answers)     --mode forecast (shuffled-environment power, three EFE formulas)
       --mode data      (the one data run, CSV / JSON / plots)
Another catalogue = one more reader returning the same neighbour arrays (see read_kt2017).

Functions copied (not imported) from the record: nu, g_law_efe, invert from EFT1's eft1.py (U320 / FRD1's algebraic
angle average); read_tsv from EFT1's eft1_env.py. Requirements: requirements.txt."""
import os, sys, csv, math, json, argparse, warnings
import numpy as np
from scipy.optimize import minimize
warnings.filterwarnings("ignore", category=RuntimeWarning, message=".*encountered in matmul")   # macOS Accelerate FP flags; values checked

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19; MPC = 3.0857e22; LN10 = math.log(10.0)
A0_CHAE = 1.2e-10
FOOTINGS = {"canonical": 9.3603e-11, "alt": 1.1312e-10, "a0_1.2e-10": 1.2e-10}
ML_K = 0.6                 # stellar M/L in K for catalogue neighbours (baryons-only run)
GAS = 1.3                  # gas allowance: cold gas = 0.3 x stars for the K-bright neighbours (a stated round number)
SIGV = 300.0               # km/s: peculiar-velocity error of a velocity-based distance (frozen)
D_SPLIT = 45.0             # Mpc: KT2017 galaxies inside, Tully 2015 nests beyond (PRIMARY rule 'combined')
RLIMS = (50.0, 100.0, 150.0)   # Mpc: sphere radii around each galaxy; PRIMARY 150
NMC = 100                  # Monte Carlo realizations of the distances
DMAX = 40.0                # Mpc: SPARC galaxies placed beyond this are not used (the near catalogue ends near 47 Mpc)
MATCH_ARCSEC = 60.0
SEED = 20261205; NBOOT = 5000; NREAL = 1000
UPS_D, UPS_B = 0.5, 0.7
T_LOW = 0.05
COLLIN_R, COLLIN_VIF = 0.8, 5.0
MU = np.linspace(-1.0, 1.0, 2001)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
HDR = ("POST HOC, information only. kappa = 1/2 FITTED; footings never pooled; adopts nothing; changes no row or gate word.")


# ------------------------------------------------------------------ the law and three external-field formulas
def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-14)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def g_iso(gN, a0):
    """the law g^2 / (a0 + g) = g_N, i.e. mu(u) = u / (1 + u), solved for g."""
    gN = np.asarray(gN, float)
    return 0.5 * gN + np.sqrt(0.25 * gN * gN + a0 * np.maximum(gN, 0.0))


def g_law_efe(x, e):
    """(a) the record's algebraic angle average (copied from EFT1 / U320): x = g_N / a0, e = Newtonian external field / a0."""
    x = np.atleast_1d(np.asarray(x, float))
    if e == 0.0:
        return nu(x) * x
    gm = np.sqrt(x[:, None] ** 2 + e * e + 2 * x[:, None] * e * MU[None, :])
    return TRAPZ(nu(gm) * (x[:, None] + e * MU[None, :]), MU, axis=1) / 2.0


def g_actual_1d(x, e):
    """(b) one-dimensional formula on actual fields: g (g + g_e) / (1 + g + g_e) = x (units of a0), g_e = nu(e) e."""
    x = np.atleast_1d(np.asarray(x, float)); ge = float(nu(e) * e) if e > 0 else 0.0
    b = ge - x
    return 0.5 * (-b + np.sqrt(b * b + 4 * x * (1.0 + ge)))


def g_chae_fit(x, e):
    """(c) Chae et al. 2020 (ApJ 904, 51) eq. (6): nu_e(z) = 1/2 - A_e/z + sqrt((1/2 - A_e/z)^2 + B_e/z),
    A_e = e (1 + e/2) / (1 + e), B_e = 1 + e; e = 0 gives the simple nu. PROVISIONAL (read from the paper's HTML page)."""
    x = np.maximum(np.atleast_1d(np.asarray(x, float)), 1e-14)
    A = e * (1 + e / 2) / (1 + e); B = 1 + e
    return (0.5 - A / x + np.sqrt((0.5 - A / x) ** 2 + B / x)) * x


FORMULAS = {"a_angle_average": g_law_efe, "b_actual_1d": g_actual_1d, "c_chae2020_fit": g_chae_fit}


def invert(xa):
    if xa == 0: return 0.0
    lo, hi = 1e-14, max(xa, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < xa: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)


# ------------------------------------------------------------------ readers
def fl(s):
    try: return float(s)
    except (TypeError, ValueError): return float("nan")


def read_tsv(path):
    rows = []; hdr = None; skip = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip(): continue
        tok = [t.strip() for t in line.rstrip("\n").split("\t")]
        if hdr is None: hdr = tok; skip = 2; continue
        if skip: skip -= 1; continue
        rows.append(dict(zip(hdr, tok)))
    return rows


def unitvec(ra, de):
    r, d = math.radians(ra), math.radians(de)
    return np.array([math.cos(d) * math.cos(r), math.cos(d) * math.sin(r), math.sin(d)])


def read_sparc(args):
    keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")
    meta = {}
    for line in open(args.sparc_table):
        tok = line.split()
        if len(tok) != 19: continue
        try: meta[tok[0]] = dict(zip(keys, [float(t) for t in tok[1:18]]))
        except ValueError: pass
    pos = {r["Name"].strip(): (fl(r["_RAJ2000"]), fl(r["_DEJ2000"])) for r in read_tsv(args.sparc_pos)}
    gals = []
    for f in sorted(os.listdir(args.rotmod_dir)):
        if not f.endswith("_rotmod.dat"): continue
        nm = f.replace("_rotmod.dat", "")
        d = np.genfromtxt(os.path.join(args.rotmod_dir, f), comments="#")
        if d.ndim != 2 or nm not in meta: continue
        gals.append(dict(name=nm, R=d[:, 0], V=d[:, 1], eV=d[:, 2], Vg=d[:, 3], Vd=d[:, 4], Vb=d[:, 5], meta=meta[nm], pos=pos.get(nm)))
    return gals


def read_kt2017(args):
    """NEAR reader. Kourkchi & Tully 2017 galaxies (table 3) with a K luminosity, each placed at its group's distance
    (table 2 Dist, else V_LS / H0_cat with H0_cat the catalogue's own median V_LS / Dist). Baryons = ML_K x GAS x L_K;
    boosted = the group's luminosity-based mass 10^logMK shared among its members in proportion to L_K (tagged)."""
    grp = {r["PGC1"].strip(): r for r in read_tsv(args.kt_groups)}
    rat = [fl(g["VLS"]) / fl(g["Dist"]) for g in grp.values() if fl(g["Dist"]) > 1.0 and fl(g["VLS"]) > 500]
    H0 = float(np.median(rat))
    def gdist(p):
        g = grp.get(p)
        if g is None: return float("nan"), float("nan")
        D = fl(g["Dist"])
        if D == D and D > 0: return D, max(D * fl(g["e_Dist"]) / 100.0, 0.0) if fl(g["e_Dist"]) == fl(g["e_Dist"]) else SIGV / H0
        D = max(fl(g["VLS"]), 50.0) / H0; return D, SIGV / H0
    rows = []
    for r in read_tsv(args.kt_galaxies):
        lk = fl(r["logK"]); p1 = r["PGC1"].strip(); D, sD = gdist(p1)
        if not (lk == lk and D == D): continue
        rows.append((r["PGC"].strip(), p1, fl(r["RAJ2000"]), fl(r["DEJ2000"]), 10 ** lk, D, sD))
    Lsum = {}
    for q in rows: Lsum[q[1]] = Lsum.get(q[1], 0.0) + q[4]
    Mtot = [10 ** fl(grp[q[1]]["logMK"]) * q[4] / Lsum[q[1]] if fl(grp[q[1]]["logMK"]) == fl(grp[q[1]]["logMK"]) else float("nan") for q in rows]
    out = dict(pgc=np.array([q[0] for q in rows]), pgc1=np.array([q[1] for q in rows]), ra=np.array([q[2] for q in rows]),
               de=np.array([q[3] for q in rows]), D=np.array([q[5] for q in rows]), sD=np.array([q[6] for q in rows]),
               Mb=ML_K * GAS * np.array([q[4] for q in rows]) * MSUN, Mt=np.array(Mtot) * MSUN, gid=np.array(["K" + q[1] for q in rows]))
    out["u"] = np.array([unitvec(a, b) for a, b in zip(out["ra"], out["de"])]); out["H0"] = H0; out["n_groups"] = len(grp)
    return out


def read_t15(args, H0):
    """FAR reader. Tully 2015 nests (table 3): distance = <Vcmba> / H0 (the table's DM is <Vcmba> / 100 exactly, i.e.
    velocity-based at H0 = 100); luminosity rescaled (100 / H0)^2, Mlum rescaled 100 / H0 (tagged choices).
    Baryons = ML_K x GAS x L_K (logLK already includes the completeness factor CF); boosted = Mlum (tagged)."""
    rows = []
    for r in read_tsv(args.t15_groups):
        V = fl(r["<Vcmba>"]); lk = fl(r["logLK"]); M = fl(r["Mlum"])
        if not (V == V and lk == lk): continue
        rows.append((r["Nest"].strip(), r["PGC1"].strip(), fl(r["_RA.icrs"]), fl(r["_DE.icrs"]), V / H0, 10 ** lk * (100.0 / H0) ** 2,
                     M * (100.0 / H0) if M == M else float("nan"), fl(r["CF"])))
    out = dict(nest=np.array([q[0] for q in rows]), pgc1=np.array([q[1] for q in rows]), D=np.array([q[4] for q in rows]),
               Mb=ML_K * GAS * np.array([q[5] for q in rows]) * MSUN, Mt=np.array([q[6] for q in rows]) * MSUN, CF=np.array([q[7] for q in rows]),
               gid=np.array(["T" + q[0] for q in rows]))
    out["sD"] = np.full(len(rows), SIGV / H0)
    out["u"] = np.array([unitvec(q[2], q[3]) for q in rows])
    memb = {}
    if args.t15_galaxies:
        for r in read_tsv(args.t15_galaxies):
            memb[r["PGC"].strip()] = (r["Nest"].strip(), r["PGC1"].strip())
    out["memb"] = memb
    return out


def neighbours(near, far, rule):
    """one neighbour list. rule 'combined' (PRIMARY): KT2017 galaxies with D <= D_SPLIT, Tully 2015 nests with D > D_SPLIT;
    'near_only': KT2017 only; 't15_only': Tully 2015 nests at every distance."""
    parts = []
    if rule in ("combined", "near_only"):
        m = near["D"] <= D_SPLIT
        parts.append({k: near[k][m] for k in ("u", "D", "sD", "Mb", "Mt", "gid")} | dict(src=np.zeros(m.sum(), int), key=near["pgc"][m]))
    if rule in ("combined", "t15_only"):
        m = far["D"] > D_SPLIT if rule == "combined" else np.ones(len(far["D"]), bool)
        parts.append({k: far[k][m] for k in ("u", "D", "sD", "Mb", "Mt", "gid")} | dict(src=np.ones(m.sum(), int), key=far["nest"][m]))
    NB = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    ug, NB["gix"] = np.unique(NB["gid"], return_inverse=True); NB["ng"] = len(ug)
    NB["gsD"] = np.zeros(len(ug)); NB["gsD"][NB["gix"]] = NB["sD"]
    return NB


def read_chae(path):
    return {r["galaxy"]: dict(U_max=fl(r["log_eN_maxclu"]), eU_max=fl(r["e_log_eN_maxclu"]), U_no=fl(r["log_eN_noclu"]))
            for r in csv.DictReader(open(path))}


# ------------------------------------------------------------------ per galaxy
def kinematics(g, a0, ud=UPS_D, ub=UPS_B):
    R = g["R"] * KPC
    gbar = (g["Vg"] * np.abs(g["Vg"]) + ud * g["Vd"] * np.abs(g["Vd"]) + ub * g["Vb"] * np.abs(g["Vb"])) * 1e6 / R
    gobs = (g["V"] * 1e3) ** 2 / R
    sig = 2.0 * np.clip(g["eV"], 1e-3, None) / (np.clip(g["V"], 1e-3, None) * LN10)        # sigma of log10 g_obs
    ok = (gbar > 0) & (gobs > 0) & np.isfinite(gbar)
    return gbar, gobs, sig, ok


def outer_mask(g, ok):
    return ok & (g["R"] > 0.67 * g["R"].max())


def place(g, near):
    """nearest KT2017 galaxy within 60 arcsec -> placed at its group distance (coherent with its group); else SPARC D."""
    if g["pos"] is None or not np.isfinite(g["pos"][0]): return None, None, g["meta"]["D"], None, g["meta"]["eD"]
    u = unitvec(*g["pos"]); c = near["u"] @ u
    j = int(np.argmax(c)); sep = math.degrees(math.acos(min(1.0, float(c[j])))) * 3600
    if sep <= MATCH_ARCSEC:
        return j, near["u"][j], float(near["D"][j]), near["gid"][j], float(near["sD"][j])
    return None, u, g["meta"]["D"], None, g["meta"]["eD"]


def env_sums(xi, Rmax, X, NB, excl, Rlims, Mkey):
    """vector field magnitude for each sphere radius in Rlims (Mpc, around the galaxy) and the tidal sum 2GM/d^3."""
    dv = X - xi; d = np.linalg.norm(dv, axis=1)
    keep = (d > 2 * Rmax * KPC) & ~excl
    M = NB[Mkey]; keep &= np.isfinite(M)
    out = {}
    for Rl in Rlims:
        k = keep & (d <= Rl * MPC)
        out[Rl] = float(np.linalg.norm((G * M[k, None] * dv[k] / d[k, None] ** 3).sum(0)))
    out["tid"] = float(np.sum(2 * G * M[keep] / d[keep] ** 3))
    far = keep & (NB["src"] == 1) & (d <= max(Rlims) * MPC)
    gfar = (G * M[far, None] * dv[far] / d[far, None] ** 3).sum(0)
    out["cos_far_to_MW"] = float(np.dot(gfar, -xi) / (np.linalg.norm(gfar) * np.linalg.norm(xi))) if np.linalg.norm(gfar) > 0 else float("nan")
    return out


def own_exclusion(g, j, near, far, NB, rule):
    """the galaxy itself (KT2017 match) and, for 't15_only', its own nest when it is the nest's brightest member."""
    ex = np.zeros(len(NB["D"]), bool); member = False
    if j is not None:
        pgc = near["pgc"][j]; member = near["pgc"][j] != near["pgc1"][j]
        ex |= (NB["src"] == 0) & (NB["key"] == pgc)
        if rule == "t15_only" and pgc in far["memb"]:
            nest, p1 = far["memb"][pgc]
            if p1 == pgc: ex |= (NB["src"] == 1) & (NB["key"] == nest)
            member = p1 != pgc
    return ex, member


def outer_residual(lgo, lgp, sig, m):
    w = 1.0 / sig[m] ** 2
    return float(np.sum(w * (lgo[m] - lgp[m])) / w.sum()), float(1.0 / math.sqrt(w.sum()))


RULES = ("combined", "near_only", "t15_only")


def build_env(args, near, far, chae, rng):
    """environment for every SPARC galaxy passing Q and inclination and placed inside DMAX; footing-independent (SI)."""
    gals = read_sparc(args); flow = [("SPARC galaxies with rotmod and master-table rows", len(gals))]
    s = [g for g in gals if g["meta"]["Q"] in (1.0, 2.0)]; flow.append(("quality flag 1 or 2", len(s)))
    s = [g for g in s if g["meta"]["Inc"] > 30.0]; flow.append(("inclination > 30 deg", len(s)))
    NBs = {r: neighbours(near, far, r) for r in RULES}
    E = []
    for g in s:
        j, u, D, gid, sD = place(g, near)
        if u is None or not (D <= DMAX): continue
        e = dict(g=g, j=j, u=u, D=D, gid=gid, sD=sD, matched=j is not None)
        for rule in RULES:
            NB = NBs[rule]; ex, mem = own_exclusion(g, j, near, far, NB, rule)
            X = NB["u"] * NB["D"][:, None] * MPC; xi = u * D * MPC
            e[rule] = dict(b=env_sums(xi, g["R"].max(), X, NB, ex, RLIMS, "Mb"), t=env_sums(xi, g["R"].max(), X, NB, ex, RLIMS, "Mt"), member=mem)
            e[rule]["ex"] = ex
        e["member"] = e["combined"]["member"]
        E.append(e)
    flow.append((f"placed inside {DMAX:.0f} Mpc (near catalogue volume)", len(E)))
    # Monte Carlo of distances (PRIMARY rule, baryons, largest sphere): coherent per group; the galaxy moves with its group
    NB = NBs["combined"]; mc = np.zeros((len(E), NMC, 2))
    gpos = {}
    for e in E:
        if e["gid"] is not None and e["gid"] not in gpos:
            ii = np.where(NB["gid"] == e["gid"])[0]; gpos[e["gid"]] = int(NB["gix"][ii[0]]) if len(ii) else None
    for k in range(NMC):
        dg = rng.normal(0.0, NB["gsD"]); Dn = np.maximum(NB["D"] + dg[NB["gix"]], 0.1); X = NB["u"] * Dn[:, None] * MPC
        gmap = {}
        for i, e in enumerate(E):
            if e["gid"] is not None and gpos.get(e["gid"]) is not None: dd = float(dg[gpos[e["gid"]]])
            else: dd = rng.normal(0, e["sD"])
            xi = e["u"] * max(e["D"] + dd, 0.1) * MPC
            o = env_sums(xi, e["g"]["R"].max(), X, NB, e["combined"]["ex"], (RLIMS[-1],), "Mb")
            mc[i, k] = (o[RLIMS[-1]], o["tid"])
    for i, e in enumerate(E):
        e["mc_sig_loge"] = float(np.std(np.log10(mc[i, :, 0]))); e["mc_sig_logtid"] = float(np.std(np.log10(mc[i, :, 1])))
        c = chae.get(e["g"]["name"]); e["chae"] = c
    return E, flow


def rows_for(E, a0):
    """per-footing rows: the a0 cut and the regressors in units of a0."""
    rows = []
    for e in E:
        g = e["g"]; gbar, gobs, sig, ok = kinematics(g, a0); om = outer_mask(g, ok)
        if np.sum(om & (gbar < a0)) < 5: continue
        iR = int(np.where(ok)[0][-1]); Tfac = g["R"][iR] * KPC / gobs[iR]
        r = dict(g=g, gbar=gbar, gobs=gobs, sig=sig, ok=ok, om=om, member=e["member"], matched=e["matched"], Dplace=e["D"], Tfac=Tfac,
                 mc_sig_loge=e["mc_sig_loge"], mc_sig_logT=e["mc_sig_logtid"])
        m = g["meta"]; r["Mbar"] = (0.5 * m["L36"] + 1.33 * m["MHI"]) * 1e9
        for rule in RULES:
            for mk, tag in (("b", ""), ("t", "_boost")):
                o = e[rule][mk]
                for Rl in RLIMS: r[f"loge_{rule}{tag}_{int(Rl)}"] = math.log10(o[Rl] / a0) if o[Rl] > 0 else float("nan")
                r[f"logT_{rule}{tag}"] = math.log10(Tfac * o["tid"]) if o["tid"] > 0 else float("nan")
            r[f"cosMW_{rule}"] = e[rule]["b"]["cos_far_to_MW"]
        c = e["chae"]
        r["loge_chae"] = (c["U_max"] + math.log10(A0_CHAE / a0)) if c else float("nan")
        r["loge_chae_no"] = (c["U_no"] + math.log10(A0_CHAE / a0)) if c else float("nan")
        rows.append(r)
    return rows


def residual_rows(rows, a0):
    for r in rows:
        lgo = np.log10(r["gobs"]); lgi = np.log10(g_iso(r["gbar"], a0))
        r["Delta"], r["eDelta"] = outer_residual(lgo, lgi, r["sig"], r["om"])
    return rows


def deficit(r, a0, formula, loge):
    """predicted outer deficit (dex) for one galaxy at Newtonian external field 10^loge (units of a0)."""
    m = r["om"]; x = r["gbar"][m] / a0; w = 1.0 / r["sig"][m] ** 2; e = 10 ** loge
    return float(np.sum(w * (np.log10(FORMULAS[formula](x, e)) - np.log10(nu(x) * x))) / w.sum())


# ------------------------------------------------------------------ statistics
def intrinsic(y, e):
    nll = lambda ls: 0.5 * np.sum(np.log(e ** 2 + math.exp(2 * ls)) + (y - np.sum(y / (e ** 2 + math.exp(2 * ls))) / np.sum(1 / (e ** 2 + math.exp(2 * ls)))) ** 2 / (e ** 2 + math.exp(2 * ls)))
    o = minimize(lambda p: nll(p[0]), [math.log(0.1)], method="Nelder-Mead"); return math.exp(o.x[0])


def wls(y, X, w):
    sw = np.sqrt(w); return np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]


def boot(y, X, w, rng, nb=NBOOT):
    n = len(y); B = np.empty((nb, X.shape[1]))
    for b in range(nb):
        i = rng.integers(0, n, n); B[b] = wls(y[i], X[i], w[i])
    return B


def collinearity(le, lT):
    r = float(np.corrcoef(le, lT)[0, 1]); return r, 1.0 / (1.0 - r * r)


def verdict(bE, sE, bT, sT, r, vif, bE_low=None, sE_low=None):
    """the pasted numeric rules, renamed words and order of evaluation as frozen (criteria C9)."""
    zE, zT = bE / sE, bT / sT
    low_ok = (bE_low is not None and np.isfinite(bE_low) and bE_low < 0 and abs(bE_low / sE_low) > 3)
    if bE < 0 and abs(zE) > 3 and (abs(zT) < 2 or low_ok): return "UNIFORM-FIELD SLOPE BEYOND 3 SIGMA, TIDES FLAT"
    if abs(r) > COLLIN_R or vif > COLLIN_VIF: return "UNDECIDED (collinearity)"
    if bE > 0 and abs(zE) >= 2: return "OPPOSITE SIGN (outside the pasted rules)"
    if abs(zE) < 2:
        return "NO UNIFORM-FIELD SLOPE ONCE TIDES ARE CONTROLLED" + (" (FOLLOWS TIDES)" if abs(zT) >= 2 else "")
    if abs(zE) <= 3: return "UNDECIDED (2 to 3 sigma)"
    return "UNDECIDED (tides load too)"


def sweep_deficit(r, a0, mem):
    """form B SWEEP (FCG1 L-ACT primary cell): a member graded INSIDE is Newtonian beyond R_A; others 0. Same weights as Delta."""
    if mem is None: return float("nan")
    m = mem.get(r["g"]["name"])
    if m is None or not m["inside"]: return 0.0
    om = r["om"]; w = 1.0 / r["sig"][om] ** 2; R = r["g"]["R"][om]; gb = r["gbar"][om]
    dl = np.where(R > m["RA"], np.log10(gb) - np.log10(g_iso(gb, a0)), 0.0)
    return float(np.sum(w * dl) / w.sum())


def matched_split(rows, key_e, key_T, rng):
    e = np.array([r[key_e] for r in rows]); T = 10 ** np.array([r[key_T] for r in rows]); y = np.array([r["Delta"] for r in rows])
    lm = np.log10([r["Mbar"] for r in rows]); q1, q3 = np.quantile(e, [0.25, 0.75])
    hi = np.where((e >= q3) & (T < T_LOW))[0]; lo = np.where(e <= q1)[0]
    if len(hi) < 3 or len(lo) < 3: return dict(n_hi=int(len(hi)), n_lo=int(len(lo)), D=float("nan"), sD=float("nan"))
    mt = lo[np.argmin(np.abs(lm[hi][:, None] - lm[lo][None, :]), axis=1)]
    d = y[hi] - y[mt]; bs = [np.mean(d[rng.integers(0, len(d), len(d))]) for _ in range(NBOOT)]
    return dict(n_hi=int(len(hi)), n_lo=int(len(lo)), n_lo_used=int(len(set(mt))), D=float(np.mean(d)), sD=float(np.std(bs)),
                hi=[rows[i]["g"]["name"] for i in hi], matched=[rows[i]["g"]["name"] for i in mt])


def free_ups(r, a0):
    """FIT: per-galaxy Upsilon_disk, Upsilon_bulge with Gaussian priors N(0.5, 0.125), N(0.7, 0.175); no verdict word."""
    g = r["g"]
    def chi(p):
        gb, go, sg, ok = kinematics(g, a0, p[0], p[1]); m = ok
        if m.sum() < 3: return 1e30
        res = (np.log10(go[m]) - np.log10(g_iso(gb[m], a0))) / sg[m]
        return float(np.sum(res ** 2) + ((p[0] - 0.5) / 0.125) ** 2 + ((p[1] - 0.7) / 0.175) ** 2)
    o = minimize(chi, [0.5, 0.7], method="L-BFGS-B", bounds=[(0.05, 2.0), (0.05, 2.0)])
    gb, go, sg, ok = kinematics(g, a0, *o.x); m = outer_mask(g, ok)
    if m.sum() < 1: return float("nan"), o.x
    return outer_residual(np.log10(go), np.log10(g_iso(gb, a0)), sg, m)[0], o.x


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    for k in ("rotmod-dir", "sparc-table", "sparc-pos", "kt-galaxies", "kt-groups", "t15-groups", "chae", "out"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--t15-galaxies", default=None, help="Tully 2015 table 5 (galaxy level): own-nest rule of the t15_only sensitivity")
    ap.add_argument("--mode", required=True, choices=("inventory", "ka", "forecast", "data"))
    ap.add_argument("--record-match", default=None, help="optional: CFG393 match table, for a known-answer cross-check only")
    ap.add_argument("--fcg1-json", default=None, help="optional: the record's FCG1 member geometry, for form B's SWEEP projection")
    args = ap.parse_args(); os.makedirs(args.out, exist_ok=True)
    MEM = {}
    if args.fcg1_json:
        jj = json.load(open(args.fcg1_json))["members"]; MEM = {f: {m["name"]: m for m in jj[f]} for f in jj}
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    P(f"sparc_efe_vs_tides --mode {args.mode}. {HDR}")
    near = read_kt2017(args); far = read_t15(args, near["H0"]); chae = read_chae(args.chae)
    P(f"near catalogue (KT2017): {len(near['pgc'])} galaxies with K luminosity in {near['n_groups']} groups; H0_cat {near['H0']:.2f} km/s/Mpc")
    P(f"far catalogue (Tully 2015 nests): {len(far['D'])} nests; {int(np.sum(far['D'] <= 150))} within 150 Mpc of the Milky Way at H0_cat; "
      f"beyond D_SPLIT {D_SPLIT:.0f} Mpc: {int(np.sum(far['D'] > D_SPLIT))}; table 5 memberships read: {len(far['memb'])}")
    E, FLOW0 = build_env(args, near, far, chae, np.random.default_rng(SEED))
    ROWS, FLOW = {}, {}
    for f, a0 in FOOTINGS.items():
        ROWS[f] = rows_for(E, a0)
        FLOW[f] = FLOW0 + [("at least 5 outer points (R > 0.67 R_max) with g_bar < a0", len(ROWS[f]))]
    J = dict(mode=args.mode, header=HDR)
    PE, PT = "loge_combined_150", "logT_combined"

    if args.mode == "inventory":
        cfb = [(lo, hi, float(np.median(far["CF"][(far["D"] * near["H0"] >= lo) & (far["D"] * near["H0"] < hi)]))) for lo, hi in ((0, 3000), (3000, 6000), (6000, 10000), (10000, 24000))]
        P("completeness: median CF of Tully 2015 nests by velocity: " + "; ".join(f"{lo}-{hi} km/s {c:.2f}" for lo, hi, c in cfb))
        for f, a0 in FOOTINGS.items():
            P(f"\n[{f}] a0 = {a0:.4e} m/s^2; cut flow (no residual formed):")
            for lab, n in FLOW[f]: P(f"  {n:4d}  {lab}")
            rows = ROWS[f]; A = lambda k: np.array([r[k] for r in rows], float)
            le, lT = A(PE), A(PT); r_, vif = collinearity(le, lT)
            P(f"  members {sum(r['member'] for r in rows)}; matched to KT2017 {sum(r['matched'] for r in rows)}; with Chae's field {int(np.sum(np.isfinite(A('loge_chae'))))}")
            P(f"  PRIMARY e (combined, baryons, 150 Mpc): log e median {np.median(le):+.2f}, sd {np.std(le):.3f}; log T median {np.median(lT):+.2f}, sd {np.std(lT):.3f}; "
              f"T < {T_LOW}: {int(np.sum(10 ** lT < T_LOW))} of {len(lT)}")
            P(f"  COLLINEARITY (pasted definitions): r(log e, log T) = {r_:+.3f}, VIF = {vif:.2f} -> "
              f"{'STRONG: clause (iii) applies' if (abs(r_) > COLLIN_R or vif > COLLIN_VIF) else 'below the frozen line (|r| <= 0.8 and VIF <= 5)'}")
            raw = np.log10([10 ** r[PT] / r["Tfac"] for r in rows]); r2, v2 = collinearity(le, raw)
            P(f"  without the R_max / g_obs(R_max) factor (raw sum 2GM/d^3): r = {r2:+.3f}, VIF {v2:.2f}")
            sig = A("mc_sig_loge"); sigT = A("mc_sig_logT")
            P(f"  distance Monte Carlo ({NMC}): median sigma(log e) {np.median(sig):.3f} dex against the spread {np.std(le):.3f} -> reliability "
              f"{max(0.0, 1 - np.mean(sig ** 2) / np.var(le)):.2f}; median sigma(log T) {np.median(sigT):.3f} against {np.std(lT):.3f} -> "
              f"{max(0.0, 1 - np.mean(sigT ** 2) / np.var(lT)):.2f}")
            for Rl in RLIMS[:-1]:
                d = A(f"loge_combined_{int(Rl)}") - le
                P(f"  convergence: log e({int(Rl)} Mpc) - log e(150 Mpc): median {np.median(d):+.3f}, sd {np.std(d):.3f}; Spearman-like r {np.corrcoef(A(f'loge_combined_{int(Rl)}'), le)[0, 1]:+.3f}")
            for rule in ("near_only", "t15_only"):
                x = A(f"loge_{rule}_150"); mm = np.isfinite(x)
                P(f"  rule {rule}: r with PRIMARY e {np.corrcoef(x[mm], le[mm])[0, 1]:+.3f}, median offset {np.median(x[mm] - le[mm]):+.3f} dex")
            xb = A("loge_combined_boost_150"); P(f"  boosted (luminosity-based total masses): r with baryons e {np.corrcoef(xb, le)[0, 1]:+.3f}, median offset {np.median(xb - le):+.3f} dex; "
                                                f"r(boosted e, boosted T) {collinearity(xb, A('logT_combined_boost'))[0]:+.3f}")
            cm = A("cosMW_combined"); P(f"  far-field direction: median cosine with the direction to the Milky Way {np.nanmedian(cm):+.2f} (selection-gradient diagnostic)")
            m = np.isfinite(A("loge_chae"))
            if m.sum() > 5:
                c = A("loge_chae")[m]; r3, v3 = collinearity(c, lT[m])
                from scipy.stats import spearmanr
                P(f"  Chae maxclu e: vs PRIMARY e Pearson {np.corrcoef(c, le[m])[0, 1]:+.3f}, Spearman {spearmanr(c, le[m])[0]:+.3f}, median offset {np.median(le[m] - c):+.3f} dex; "
                  f"vs T r {r3:+.3f}, VIF {v3:.2f} (N {int(m.sum())})")
            J[f] = dict(flow=FLOW[f], r=r_, vif=vif)
        json.dump(J, open(os.path.join(args.out, "inventory.json"), "w"), indent=1)
        open(os.path.join(args.out, "inventory.out"), "w").write("\n".join(L) + "\n"); return

    # regressor sets (name -> (key_e, key_T)); boosted shares T_boost
    RSETS = {"catalogue_baryons": (PE, PT), "catalogue_boosted": ("loge_combined_boost_150", "logT_combined_boost"),
             "chae_maxclu": ("loge_chae", PT), "chae_noclu": ("loge_chae_no", PT),
             "t15_only_baryons": ("loge_t15_only_150", "logT_t15_only"), "near_only_baryons": ("loge_near_only_150", "logT_near_only")}

    def arrays(rows, rs):
        ke, kT = RSETS[rs]; S = [r for r in rows if np.isfinite(r[ke]) and np.isfinite(r[kT])]
        le = np.array([r[ke] for r in S]); lT = np.array([r[kT] for r in S])
        return S, le, lT, np.column_stack([np.ones(len(S)), le, lT])

    if args.mode == "ka":
        ok = True
        for f, a0 in FOOTINGS.items():
            rows = ROWS[f]
            # KA1: a galaxy built from the law reads zero
            mx = 0.0
            for r in rows:
                go = g_iso(r["gbar"], a0); lgo = np.log10(go)
                mx = max(mx, abs(outer_residual(lgo, np.log10(g_iso(r["gbar"], a0)), r["sig"], r["om"])[0]))
            P(f"KA1 [{f}] law-built galaxies: max |Delta| {mx:.1e} (line 1e-12) -> {'PASS' if mx <= 1e-12 else 'FAIL'}"); ok &= mx <= 1e-12
            # KA2: g_bar equals the record grader's expression sign(Vg) Vg^2 + U Vd^2 + 1.4 U Vb^2 at U = 0.5
            md = 0.0
            for r in rows:
                g = r["g"]; ref = (np.sign(g["Vg"]) * g["Vg"] ** 2 + 0.5 * g["Vd"] ** 2 + 0.7 * g["Vb"] ** 2) * 1e6 / (g["R"] * KPC)
                md = max(md, float(np.max(np.abs(r["gbar"] / ref - 1)[np.isfinite(ref) & (ref != 0)])))
            P(f"KA2 [{f}] g_bar vs the record grader's expression: max rel diff {md:.1e} (1e-12) -> {'PASS' if md <= 1e-12 else 'FAIL'}"); ok &= md <= 1e-12
            # KA5: formula limits
            x = np.logspace(-3, 1, 40); lim = max(float(np.max(np.abs(FORMULAS[k](x, 0.0) / (nu(x) * x) - 1))) for k in FORMULAS)
            gb = g_actual_1d(x, 0.05); ge = float(nu(0.05) * 0.05); eq = float(np.max(np.abs(gb * (gb + ge) / (1 + gb + ge) / x - 1)))
            P(f"KA5 [{f}] every formula at e = 0 equals the isolated law: {lim:.1e}; formula (b) solves its equation to {eq:.1e} (1e-12) -> "
              f"{'PASS' if lim <= 1e-12 and eq <= 1e-12 else 'FAIL'}"); ok &= lim <= 1e-12 and eq <= 1e-12
        if args.record_match:
            rec = {r["sparc_name"]: r for r in csv.DictReader(open(args.record_match))}
            gals = read_sparc(args); agree = tot = 0
            for g in gals:
                j = place(g, near)[0]; r = rec.get(g["name"])
                if r is None or r["catalogue"] != "KT2017" or r["flag"] != "OK": continue
                tot += 1; agree += (j is not None and near["pgc"][j] == r["pgc"].strip())
            P(f"KA6 positional match vs the record's CFG393 match table: {agree} / {tot} agree (line >= 95 %) -> {'PASS' if agree >= 0.95 * tot else 'FAIL'}")
            ok &= agree >= 0.95 * tot
        # KA3 / KA4 (shuffled environment; synthetic plants) on the primary footing
        f, a0 = "canonical", FOOTINGS["canonical"]; rows = residual_rows(ROWS[f], a0)
        S, le, lT, X = arrays(rows, "catalogue_baryons"); y = np.array([r["Delta"] for r in S]); ey = np.array([r["eDelta"] for r in S])
        s_int = intrinsic(y, ey); w = 1 / (ey ** 2 + s_int ** 2); rng = np.random.default_rng(SEED)
        b0 = np.array([wls(y, np.column_stack([np.ones(len(y)), le[p], lT[p]]), w)[1] for p in [rng.permutation(len(y)) for _ in range(NREAL)]])
        k3 = abs(b0.mean()) < 3 * b0.std() / math.sqrt(NREAL)
        P(f"KA3 shuffled environment: mean b_EFE {b0.mean():+.4f}, sd {b0.std():.4f}, line 3 sd/sqrt(R) = {3 * b0.std() / math.sqrt(NREAL):.4f} -> {'PASS' if k3 else 'FAIL'}"); ok &= k3
        for fm in FORMULAS:
            d = np.array([deficit(r, a0, fm, l) for r, l in zip(S, le)]); bp = wls(d, X, w)
            syn = np.array([wls(d + rng.normal(0, np.sqrt(ey ** 2 + s_int ** 2)), X, w)[1] for _ in range(300)])
            k4 = abs(syn.mean() - bp[1]) < 3 * syn.std() / math.sqrt(300)
            P(f"KA4 [{fm}] synthetic galaxies (planted deficit + the real noise level): recovered b_EFE {syn.mean():+.5f} vs planted {bp[1]:+.5f} "
              f"(line 3 sd/sqrt(300) = {3 * syn.std() / math.sqrt(300):.5f}) -> {'PASS' if k4 else 'FAIL'}"); ok &= k4
        P(f"KNOWN ANSWERS: {'PASS' if ok else 'FAIL'}"); J["pass"] = bool(ok)
        open(os.path.join(args.out, "ka.out"), "w").write("\n".join(L) + "\n"); return

    if args.mode == "forecast":
        J["forecast"] = {}
        for f, a0 in FOOTINGS.items():
            rows = residual_rows(ROWS[f], a0)
            for rs in ("catalogue_baryons", "catalogue_boosted", "chae_maxclu"):
                S, le, lT, X = arrays(rows, rs); y = np.array([r["Delta"] for r in S]); ey = np.array([r["eDelta"] for r in S])
                s_int = intrinsic(y, ey); w = 1 / (ey ** 2 + s_int ** 2); n = len(y); rng = np.random.default_rng(SEED)
                perms = [rng.permutation(n) for _ in range(NREAL)]
                Z = np.array([wls(y, np.column_stack([np.ones(n), le[p], lT[p]]), w) for p in perms])
                sdE, sdT = float(Z[:, 1].std()), float(Z[:, 2].std())
                p0 = perms[0]; Xp = np.column_stack([np.ones(n), le[p0], lT[p0]])
                o = dict(n=n, s_int=s_int, Z_mean=[float(Z[:, 1].mean()), float(Z[:, 2].mean())], Z_sd=[sdE, sdT], formulas={})
                key = f"{f}|{rs}"
                P(f"\n[{key}] N {n}; intrinsic scatter {s_int:.3f} dex; shuffled-environment slopes: b_EFE {Z[:, 1].mean():+.4f} +- {sdE:.4f}, b_tidal {Z[:, 2].mean():+.4f} +- {sdT:.4f}")
                for fm in FORMULAS:
                    d = np.array([deficit(r, a0, fm, l) for r, l in zip(S, le)]); bp = wls(d, X, w)
                    dp = np.array([deficit(r, a0, fm, l) for r, l in zip(S, le[p0])])
                    Bb = boot(y + dp, Xp, w, np.random.default_rng(SEED + 1), 1000); sb = float(Bb[:, 1].std())
                    zz = (bp[1] + Z[:, 1] - Z[:, 1].mean()) / sb; pclear = float(np.mean(zz < -3))
                    sbT = float(Bb[:, 2].std())
                    o["formulas"][fm] = dict(mean_deficit=float(d.mean()), min_deficit=float(d.min()), b_EFE=float(bp[1]), b_tidal=float(bp[2]),
                                            sigma_boot=sb, sigma_boot_tidal=sbT, S=float(abs(bp[1]) / sb), p_clear_3sigma=pclear)
                    P(f"  {fm:16s}: deficit mean {d.mean():+.4f} (min {d.min():+.4f}) dex; planted b_EFE {bp[1]:+.4f} (b_tidal {bp[2]:+.4f}); "
                      f"bootstrap sigma {sb:.4f} / {sbT:.4f}; |b_EFE|/sigma {abs(bp[1]) / sb:.2f}; chance of clearing 3 sigma {pclear:.3f}"
                      + ("  [boosted field run through the bare law: an upper bracket]" if rs == "catalogue_boosted" else ""))
                # pure-tide plants
                dref = np.array([deficit(r, a0, "b_actual_1d", l) for r, l in zip(S, le)]); beta = float(np.std(dref)) if np.std(dref) > 0 else 0.01
                tl = []
                for lab, sig_ in (("log-T plant", (lT - lT.mean()) / lT.std()), ("linear-T plant", (10 ** lT - np.mean(10 ** lT)) / np.std(10 ** lT))):
                    bt = wls(-beta * sig_, X, w)
                    tl.append(dict(plant=lab, beta=beta, b_EFE=float(bt[1]), b_tidal=float(bt[2]), b_EFE_in_sigma=float(bt[1] / sdE), b_tidal_in_sigma=float(bt[2] / sdT)))
                    P(f"  pure tide ({lab}, -{beta:.4f} dex per sd): loads b_EFE {bt[1]:+.4f} ({bt[1] / sdE:+.2f} sd), b_tidal {bt[2]:+.4f} ({bt[2] / sdT:+.2f} sd)")
                o["tide_plants"] = tl; r_, vif = collinearity(le, lT); o["r"], o["vif"] = r_, vif
                if f in MEM:
                    dB = np.array([sweep_deficit(r, a0, MEM[f]) for r in S]); bB = wls(dB, X, w)
                    o["sweep"] = dict(n_moved=int(np.sum(dB < 0)), b_EFE=float(bB[1]), b_tidal=float(bB[2]), mean=float(dB.mean()))
                    P(f"  form B SWEEP projection: {int(np.sum(dB < 0))} members moved; b_EFE {bB[1]:+.4f}, b_tidal {bB[2]:+.4f}")
                P(f"  collinearity r {r_:+.3f}, VIF {vif:.2f}"); J["forecast"][key] = o
        json.dump(J, open(os.path.join(args.out, "forecast.json"), "w"), indent=1)
        open(os.path.join(args.out, "forecast.out"), "w").write("\n".join(L) + "\n"); return

    if args.mode == "data":
        import plots
        J["regressions"] = {}; J["split"] = {}; per = []
        for f, a0 in FOOTINGS.items():
            rows = residual_rows(ROWS[f], a0)
            for rs in RSETS:
                S, le, lT, X = arrays(rows, rs); y = np.array([r["Delta"] for r in S]); ey = np.array([r["eDelta"] for r in S])
                s_int = intrinsic(y, ey); w = 1 / (ey ** 2 + s_int ** 2); rng = np.random.default_rng(SEED)
                b = wls(y, X, w); B = boot(y, X, w, rng); sE, sT = float(B[:, 1].std()), float(B[:, 2].std())
                low = 10 ** lT < T_LOW; bl = sl = float("nan")
                if low.sum() >= 10:
                    Xl = np.column_stack([np.ones(int(low.sum())), le[low]]); bl = float(wls(y[low], Xl, w[low])[1])
                    sl = float(boot(y[low], Xl, w[low], rng, 2000)[:, 1].std())
                r_, vif = collinearity(le, lT); word = verdict(b[1], sE, b[2], sT, r_, vif, bl, sl)
                swp = None
                if f in MEM:
                    dB = np.array([sweep_deficit(r, a0, MEM[f]) for r in S]); swp = float(wls(dB, X, w)[1])
                yf = np.array([free_ups(r, a0)[0] for r in S]); mfin = np.isfinite(yf)
                bf = wls(yf[mfin], X[mfin], w[mfin]); Bf = boot(yf[mfin], X[mfin], w[mfin], rng, 2000)
                key = f"{f}|{rs}"
                J["regressions"][key] = dict(n=len(y), s_int=s_int, b0=float(b[0]), b_EFE=float(b[1]), s_EFE=sE, b_tidal=float(b[2]), s_tidal=sT,
                                             z_EFE=float(b[1] / sE), z_tidal=float(b[2] / sT), r=r_, vif=vif, n_lowT=int(low.sum()),
                                             b_EFE_lowT=bl, s_EFE_lowT=sl, word=word, sweep_projection_b_EFE=swp, FIT_free_upsilon=dict(b_EFE=float(bf[1]), s_EFE=float(Bf[:, 1].std()),
                                             b_tidal=float(bf[2]), s_tidal=float(Bf[:, 2].std())))
                P(f"[{key}] N {len(y)}: b_EFE {b[1]:+.4f} +- {sE:.4f} (z {b[1] / sE:+.2f}); b_tidal {b[2]:+.4f} +- {sT:.4f} (z {b[2] / sT:+.2f}); "
                  f"r {r_:+.3f} VIF {vif:.2f}; T < {T_LOW}: N {int(low.sum())}, b_EFE {bl:+.4f} +- {sl:.4f} -> **{word}**")
                P(f"    FIT free Upsilon (no word): b_EFE {bf[1]:+.4f} +- {Bf[:, 1].std():.4f}; b_tidal {bf[2]:+.4f} +- {Bf[:, 2].std():.4f}")
                if rs in ("catalogue_baryons", "chae_maxclu"):
                    sp = matched_split(S, RSETS[rs][0], RSETS[rs][1], rng); J["split"][key] = sp
                    P(f"    matched-control split: top-quartile e with T < {T_LOW}: {sp['n_hi']}; bottom quartile: {sp['n_lo']}; "
                      f"Delta(high) - Delta(matched low) = {sp['D']:+.4f} +- {sp['sD']:.4f} dex")
                if f == "canonical" and rs == "catalogue_baryons":
                    PRIM = dict(S=S, le=le, lT=lT, y=y, B=B, b=b, a0=a0, key=key, w=w, split=sp)
                    for r, yy, ff in zip(S, y, yf):
                        g = r["g"]
                        per.append(dict(galaxy=g["name"], M_bar_Msun=r["Mbar"], R_max_kpc=float(g["R"].max()), Delta_dex=r["Delta"], eDelta_dex=r["eDelta"],
                                        Delta_freeUps_FIT=float(ff), log10_e_catalogue=r[PE], log10_T_catalogue=r[PT], sigma_log10_e_MC=r["mc_sig_loge"], sigma_log10_T_MC=r["mc_sig_logT"],
                                        log10_e_catalogue_50Mpc=r["loge_combined_50"], log10_e_catalogue_100Mpc=r["loge_combined_100"],
                                        log10_e_catalogue_boosted=r["loge_combined_boost_150"], log10_T_catalogue_boosted=r["logT_combined_boost"],
                                        log10_e_t15_only=r["loge_t15_only_150"], log10_e_near_only=r["loge_near_only_150"],
                                        log10_e_chae_maxclu=r["loge_chae"], log10_e_chae_noclu=r["loge_chae_no"], member=int(r["member"]),
                                        matched_to_catalogue=int(r["matched"]), D_placed_Mpc=r["Dplace"], D_sparc_Mpc=g["meta"]["D"],
                                        Q=int(g["meta"]["Q"]), Inc_deg=g["meta"]["Inc"], n_outer=int(r["om"].sum()),
                                        Rmax_over_gobs_s2=r["Tfac"], cos_farfield_to_MW=r["cosMW_combined"]))
        keys = list(per[0].keys())
        with open(os.path.join(args.out, "per_galaxy_canonical.csv"), "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); [wr.writerow(p) for p in per]
        J["per_galaxy_canonical"] = per
        json.dump(per, open(os.path.join(args.out, "per_galaxy_canonical.json"), "w"), indent=1)
        fc = json.load(open(os.path.join(args.out, "forecast.json")))["forecast"][PRIM["key"]]
        plots.make_all(PRIM, fc, args.out, T_LOW, g_iso, outer_points=lambda r: (r["g"]["R"] / r["g"]["R"].max(), np.log10(r["gobs"]) - np.log10(g_iso(r["gbar"], PRIM["a0"])), r["sig"], r["ok"]))
        json.dump(J, open(os.path.join(args.out, "data.json"), "w"), indent=1)
        open(os.path.join(args.out, "data.out"), "w").write("\n".join(L) + "\n"); return


if __name__ == "__main__":
    main()

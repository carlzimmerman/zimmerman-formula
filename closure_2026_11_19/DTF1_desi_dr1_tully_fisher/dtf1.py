"""DTF1: the law's rotation speed at the measured radius (0.4 R26) against DESI DR1 Tully-Fisher velocities,
reconstructed from public DR1 redshifts (desi_dr1.zpix) and SGA-2020 geometry, with a Newton twin.
Frozen rules: FROZEN_CRITERIA.md in this directory (sha256 printed). TEST lane; adopts nothing.

usage: python3 -I -B dtf1.py <lane_dir> <data_dir> <mode>    mode in {canonical, alt, NULL, MUT, KA}
kappa = 1/2 FITTED; not theory closed.
"""
import csv, hashlib, itertools, json, math, os, sys
import numpy as np
from scipy.special import i0e, i1e, k0e, k1e

LANE, DATA, MODE = sys.argv[1], sys.argv[2], sys.argv[3]
assert MODE in ("canonical", "alt", "NULL", "MUT", "KA", "NULLX", "MUTX"), MODE
REPO = os.path.abspath(os.path.join(LANE, "..", ".."))

# ------------------------------------------------------------------ constants (SQM1 / MDZ1)
G_SI, C, MSUN = 6.67430e-11, 2.99792458e8, 1.98847e30
PC = 3.0856775814913673e16
KPC = 1.0e3 * PC
MPC_M = 1.0e6 * PC
ARCSEC = math.pi / (180.0 * 3600.0)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT_H_NATIVE = {"canonical": 0.667, "alt": 0.806}
OM = 0.30
MSUN_R_AB, MSUN_W1_VEGA, W1_AB_TO_VEGA, UPS_W1 = 4.65, 3.24, 2.699, 0.6
R_G, R_R = 3.214, 2.165
BELL = (-0.306, 1.097, -0.093)
ZIB = (-0.840, 1.654, 0.0)
Q0 = 0.2
SIG_Z_EXTRA = 7.0e3 / C
T_A, T_B = 0.20, 0.15

OUT = []


def say(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def fl(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except Exception:
        return float("nan")


def readcsv(p):
    return list(csv.DictReader(open(p, newline="")))


say("DTF1: the law at 0.4 R26 vs DESI DR1 Tully-Fisher velocities (reconstructed from public DR1). mode " + MODE)
say("FROZEN_CRITERIA.md sha256 " + sha(os.path.join(LANE, "FROZEN_CRITERIA.md")))
J = {"mode": MODE, "criteria_sha256": sha(os.path.join(LANE, "FROZEN_CRITERIA.md")), "inputs": {}}

# ------------------------------------------------------------------ physics
def vn2_disc(R, M, h):
    """thin exponential disc: V^2 = 2 G M / h y^2 [I0K0 - I1K1](y), y = R/(2h) (SI)."""
    y = R / (2.0 * h)
    return 2.0 * G_SI * M / h * y * y * (i0e(y) * k0e(y) - i1e(y) * k1e(y))


def g_law(gN, a0):
    return 0.5 * gN * (1.0 + np.sqrt(1.0 + 4.0 * a0 / np.maximum(gN, 1e-300)))


def dM_law(gobs, gN, a0):
    return np.log10(gobs * gobs / ((gobs + a0) * gN))


def dM_newton(gobs, gN):
    return np.log10(gobs / gN)


# ------------------------------------------------------------------ known answers KA1-KA4
KA = {}
H0_674 = 67.4e3 / MPC_M
a0c = C * H0_674 / 2 * math.sqrt(3 * 0.685 / (8 * math.pi))
KA["KA1"] = (abs(a0c / FOOT["canonical"] - 1) <= 5e-4, f"canonical a0 from H0 67.4, Om_L 0.685: {a0c:.5e}")
hh = 3.0 * KPC; Mt = 1e10 * MSUN
k2a = float(vn2_disc(60 * hh, Mt, hh) * 60 * hh / (G_SI * Mt))
Rg = np.linspace(0.5, 5, 9001) * hh
v2 = vn2_disc(Rg, Mt, hh); ip = int(np.argmax(v2))
k2b, k2c = Rg[ip] / hh, float(v2[ip] * hh / (G_SI * Mt))
KA["KA2"] = (abs(k2a - 1) < 0.01 and 2.12 <= k2b <= 2.20 and 0.380 <= k2c <= 0.395,
             f"V^2R/GM at 60h {k2a:.4f}; peak R/h {k2b:.3f}, V^2 h/GM {k2c:.4f}")
R3 = 300 * hh
gN3 = vn2_disc(R3, Mt, hh) / R3
V3 = math.sqrt(float(g_law(gN3, FOOT["canonical"])) * R3)
k3 = V3 ** 4 / (G_SI * Mt * FOOT["canonical"])
KA["KA3"] = (abs(k3 - 1) < 0.02, f"deep limit V^4/(G M a0) = {k3:.4f}")
k4 = (2.0e5) ** 4 / (G_SI * FOOT["canonical"]) / MSUN
KA["KA4"] = (abs(k4 / 1.288e11 - 1) < 0.005, f"V 200 km/s -> V^4/(G a0) = {k4:.4e} Msun")

# ------------------------------------------------------------------ xGASS gas prior (KA7)
XG = os.path.join(REPO, "real_research", "data", "xgass", "xGASS_representative_sample.ascii")
J["inputs"]["xgass"] = sha(XG)
hdr = None; rows = []
for line in open(XG):
    if line.startswith("#"):
        hdr = line[1:].split(); continue
    if line.strip():
        rows.append(line.split())
X = {k: np.array([fl(r[i]) for r in rows]) for i, k in enumerate(hdr) if k not in ("SDSS",)}


def wmedian(v, w):
    o = np.argsort(v); v, w = v[o], w[o]; c = np.cumsum(w)
    return float(v[np.searchsorted(c, 0.5 * c[-1])])


def xgass_line(mask):
    lm, gf, w = X["lgMstar"][mask], X["lgGF"][mask], X["weight"][mask]
    edges = np.arange(9.0, 11.5 + 1e-9, 0.25); xs, ys = [], []
    for lo in edges[:-1]:
        m = (lm >= lo) & (lm < lo + 0.25) & np.isfinite(gf) & (w > 0)
        if m.sum() >= 5:
            xs.append(lo + 0.125); ys.append(wmedian(gf[m], w[m]))
    b, a = np.polyfit(xs, ys, 1)
    return float(a), float(b), list(zip(xs, ys))


GAS = {"G1": xgass_line(np.isfinite(X["NUVr"]) & (X["NUVr"] < 4.0)), "G2": xgass_line(np.ones(len(rows), bool))}
k7 = GAS["G1"][0] + GAS["G1"][1] * 10.0
KA["KA7"] = (-1.2 <= k7 <= -0.3, f"xGASS G1 log(MHI/M*) at log M* 10 = {k7:.3f}; G2 {GAS['G2'][0] + GAS['G2'][1] * 10:.3f}")


def gas_mass(lms, G, fh2):
    """M_gas in Msun for log M* array."""
    if G == "G0":
        return np.zeros_like(lms)
    if G == "G3":
        return 10 ** (-0.456 * lms + 4.19 + lms) * (1 + fh2)      # SPARC relation; M_gas already includes He
    a, b, _ = GAS[G]
    return 1.33 * 10 ** (np.minimum(a + b * lms, 1.0) + lms) * (1 + fh2)


# ------------------------------------------------------------------ SPARC positive control (KA6)
SP = os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")
J["inputs"]["sparc"] = sha(SP)
sp = []
for line in open(SP):
    t = line.split()          # whitespace columns (the file's byte offsets are shifted against its header)
    if len(t) < 18:
        continue
    try:
        T = int(t[1]); inc = float(t[5]); L = float(t[7]); Rd = float(t[11])
        MHI = float(t[13]); Vf = float(t[15]); Q = int(t[17])
    except ValueError:
        continue
    sp.append((inc, L, Rd, MHI, Vf, Q))
sp = np.array(sp)
m = (sp[:, 5] <= 2) & (sp[:, 0] >= 30) & (sp[:, 4] > 0) & (sp[:, 2] > 0)
spd = sp[m]
k6 = {}
for nm, a0 in FOOT.items():
    hd = spd[:, 2] * KPC; R = 5 * hd
    gN = (vn2_disc(R, 0.5 * spd[:, 1] * 1e9 * MSUN, hd) + vn2_disc(R, 1.33 * spd[:, 3] * 1e9 * MSUN, 2 * hd)) / R
    go = (spd[:, 4] * 1e3) ** 2 / R
    k6[nm] = (float(np.median(dM_law(go, gN, a0))), float(np.median(dM_newton(go, gN))))
KA["KA6"] = (all(abs(v[0]) <= 0.15 and v[1] > 0.25 for v in k6.values()),
             f"SPARC N {len(spd)}: law/Newton median dM " + ", ".join(f"{k} {v[0]:+.3f}/{v[1]:+.3f}" for k, v in k6.items()))

# ------------------------------------------------------------------ DESI reconstruction
for fn in ("pv_rows.csv", "sga.csv", "centres.csv"):
    J["inputs"][fn] = sha(os.path.join(DATA, fn))
    say(f"input {fn} sha256 {J['inputs'][fn]}")
PV = readcsv(os.path.join(DATA, "pv_rows.csv"))
SGA = readcsv(os.path.join(DATA, "sga.csv"))
CEN = readcsv(os.path.join(DATA, "centres.csv"))


def arr(rows, k):
    return np.array([fl(r[k]) for r in rows])


S = {k: arr(SGA, k) for k in ("sga_id", "ra", "dec", "pa", "ba", "sma_sb26", "r_sma50", "g_mag_sb26", "r_mag_sb26",
                              "group_mult", "sersic", "ebv", "flux_w1")}
S["morph"] = np.array([(r.get("morphtype") or "").strip() for r in SGA])
_, first = np.unique(S["sga_id"], return_index=True)          # one row per SGA galaxy
keep = np.zeros(len(SGA), bool); keep[first] = True
okS = keep & np.isfinite(S["ra"]) & np.isfinite(S["dec"]) & (S["sma_sb26"] > 0)
sidx = np.where(okS)[0]


def vec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


from scipy.spatial import cKDTree
tree = cKDTree(vec(S["ra"][sidx], S["dec"][sidx]))


def spec(rows):
    d = {k: arr(rows, k) for k in ("targetid", "mean_fiber_ra", "mean_fiber_dec", "z", "zerr", "zwarn", "deltachi2",
                                   "coadd_fiberstatus")}
    d["galaxy"] = np.array([(r["spectype"] or "").strip().upper() == "GALAXY" for r in rows])
    d["prim"] = np.array([str(r["zcat_primary"]).strip().lower() in ("t", "true", "1") for r in rows])
    d["goodoff"] = (d["zwarn"] == 0) & (d["deltachi2"] > 25) & (d["coadd_fiberstatus"] == 0)
    d["good"] = d["galaxy"] & d["goodoff"]
    return d


P_, Cn = spec(PV), spec(CEN)


def host_of(ra, dec, rmax_arcsec=300.0):
    """nearest SGA galaxy in units of its R26: returns (sga row index, separation arcsec, u, pa_offset deg)."""
    ok = np.isfinite(ra) & np.isfinite(dec)
    out = np.full(len(ra), -1); sep = np.full(len(ra), np.nan); u = np.full(len(ra), np.nan); th = np.full(len(ra), np.nan)
    v = vec(ra[ok], dec[ok]); ii = np.where(ok)[0]
    rch = 2 * math.sin(math.radians(rmax_arcsec / 3600) / 2)
    for n, nb in enumerate(tree.query_ball_point(v, rch)):
        if not nb:
            continue
        nb = sidx[np.array(nb)]
        d = 2 * np.arcsin(np.linalg.norm(vec(S["ra"][nb], S["dec"][nb]) - v[n], axis=1) / 2) / ARCSEC
        uu = d / S["sma_sb26"][nb]; j = int(np.argmin(uu)); k = ii[n]; g = nb[j]
        out[k], sep[k], u[k] = g, d[j], uu[j]
        dra = (ra[k] - S["ra"][g] + 540) % 360 - 180
        th[k] = math.degrees(math.atan2(dra * math.cos(math.radians(S["dec"][g])), dec[k] - S["dec"][g])) % 180
    return out, sep, u, th


ph, psep, pu, pth = host_of(P_["mean_fiber_ra"], P_["mean_fiber_dec"])
ch, csep, cu, _ = host_of(Cn["mean_fiber_ra"], Cn["mean_fiber_dec"])
# centre candidates: centres.csv rows and PV rows within 1.5 arcsec of the host centre
cand = {}
for src, d, h, s in (("C", Cn, ch, csep), ("P", P_, ph, psep)):
    for k in np.where((h >= 0) & (s <= 1.5) & d["good"])[0]:
        cand.setdefault(int(h[k]), []).append((0 if d["prim"][k] else 1, float(s[k]), -float(d["deltachi2"][k]),
                                               float(d["z"][k]), float(d["zerr"][k]), int(d["targetid"][k])))
zc = {g: sorted(v)[0] for g, v in cand.items()}

pa_off = np.abs(((pth - S["pa"][np.maximum(ph, 0)]) + 90) % 180 - 90)
offm = (ph >= 0) & P_["goodoff"] & (pu >= 0.3) & (pu <= 0.5) & (pa_off <= 15.0)
ba = S["ba"]
cos2i = np.clip((ba ** 2 - Q0 ** 2) / (1 - Q0 ** 2), 0, 1)
sini = np.sqrt(1 - cos2i)
incl = np.degrees(np.arccos(np.sqrt(cos2i)))
fib = {}
for k in np.where(offm)[0]:
    g = int(ph[k])
    if g not in zc:
        continue
    z0, e0 = zc[g][3], math.hypot(zc[g][4], SIG_Z_EXTRA)
    z1, e1 = P_["z"][k], math.hypot(P_["zerr"][k], SIG_Z_EXTRA)
    if not (sini[g] > 0):
        continue
    Vp = C * ((1 + z1) / (1 + z0) - 1)
    eV = C * math.hypot(e1 / (1 + z0), (1 + z1) * e0 / (1 + z0) ** 2) / sini[g]
    V = abs(Vp) / sini[g] / 1e3
    if 10 < V < 1000:
        fib.setdefault(g, []).append((V, eV / 1e3, psep[k], int(P_["targetid"][k])))
GAL = []
n_pairfail = 0
for g, fs in fib.items():
    fs = list({f[3]: f for f in fs}.values())               # one entry per target
    Vs = np.array([f[0] for f in fs]); eVs = np.array([f[1] for f in fs])
    if len(Vs) > 1 and (Vs.max() - Vs.min()) / Vs.min() >= 5:
        n_pairfail += 1; continue
    w = 1 / np.maximum(eVs, 1e-3) ** 2
    GAL.append(dict(g=g, V=float(np.sum(w * Vs) / np.sum(w)), eV=float(1 / math.sqrt(np.sum(w))),
                    R_as=float(np.mean([f[2] for f in fs])), nf=len(Vs), z=zc[g][3]))
say(f"PV rows {len(PV)}; good off-centre fibres on the major axis at 0.3-0.5 R26: {int(offm.sum())}; "
    f"hosts with a good centre: {len(zc)}; galaxies with V: {len(GAL)} (pair-ratio rejections {n_pairfail})")
gi = np.array([d["g"] for d in GAL]); Vobs = np.array([d["V"] for d in GAL]); eVobs = np.array([d["eV"] for d in GAL])
Ras = np.array([d["R_as"] for d in GAL]); zz = np.array([d["z"] for d in GAL]); nfib = np.array([d["nf"] for d in GAL])
ser = S["sersic"][gi]; inc_g = incl[gi]; ba_g = ba[gi]

# ------------------------------------------------------------------ cosmology
_zg = np.linspace(0, 0.5, 5001)
_I = np.concatenate([[0], np.cumsum(0.5 * np.diff(_zg) * (1 / np.sqrt(OM * (1 + _zg[1:]) ** 3 + 1 - OM)
                                                         + 1 / np.sqrt(OM * (1 + _zg[:-1]) ** 3 + 1 - OM)))])


def dists(z, h):
    DC = C / (h * 100e3 / MPC_M) * np.interp(z, _zg, _I)
    return DC * (1 + z), DC / (1 + z)


# KA5 reconstruction fidelity (paper's cuts; not graded)
k5a = int(np.sum((ser < 2) & (inc_g > 20) & np.isfinite(Vobs)))
cal = (ser < 2) & (inc_g > 45) & (Vobs > 70) & (Vobs < 300) & (zz > 0.03) & (zz < 0.10)
k5b = float(np.median(np.log10(Vobs[cal]))) if cal.sum() else float("nan")
DL7, _ = dists(zz, 0.70)
gm, rm = S["g_mag_sb26"][gi], S["r_mag_sb26"][gi]
ebv = S["ebv"][gi]
Mr = rm - R_R * ebv - 0.90 * (1 - ba_g) - 5 * np.log10(DL7 / (10 * PC))
mm = cal & np.isfinite(Mr)
cv = np.cov(np.vstack([np.log10(Vobs[mm]), Mr[mm]]))
ev, evec = np.linalg.eigh(cv)
k5c = float(evec[1, 1] / evec[0, 1])
KA["KA5"] = (0.5 * 10262 <= k5a <= 1.5 * 10262 and abs(k5b - 2.18) <= 0.05 and -9.0 <= k5c <= -5.5,
             f"(a) N (i>20, n<2) {k5a} vs 10,262; (b) calibration-like N {int(cal.sum())} median log V {k5b:.3f} vs 2.18; "
             f"(c) orthogonal TF slope {k5c:.2f} vs -7.22")
J["KA"] = {k: {"pass": bool(v[0]), "text": v[1]} for k, v in KA.items()}
for k, v in KA.items():
    say(f"{k} {'PASS' if v[0] else 'FAIL'}: {v[1]}")
J["gas_relations"] = {k: {"a": v[0], "b": v[1], "bins": v[2]} for k, v in GAS.items()}
if not all(v[0] for v in KA.values()):
    say("A KNOWN ANSWER FAILED: stop before any word (NOT EVALUABLE until resolved).")
    J["word"] = "NOT EVALUABLE (known answer failed)"
    json.dump(J, open(os.path.join(LANE, f"dtf1_{MODE}.json"), "w"), indent=1)
    open(os.path.join(LANE, f"dtf1_{MODE}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(1)
if MODE == "KA":
    json.dump(J, open(os.path.join(LANE, f"dtf1_{MODE}.json"), "w"), indent=1)
    open(os.path.join(LANE, f"dtf1_{MODE}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0)

# ------------------------------------------------------------------ samples
R26 = S["sma_sb26"][gi]
grp = S["group_mult"][gi]
morphS = np.array([m.upper().startswith("S") for m in S["morph"][gi]])
base = (ser < 2) & np.isfinite(Vobs)
SAMPLES = {
    "S0": base & (inc_g >= 45) & (zz > 0.02) & (zz < 0.10) & (grp == 1),
    "S1": base & (inc_g >= 60) & (zz > 0.02) & (zz < 0.10) & (grp == 1),
    "S2": base & (inc_g >= 45) & (zz > 0.03) & (zz < 0.10) & (grp == 1),
    "S3": base & (inc_g >= 45) & (zz > 0.02) & (zz < 0.10),
    "S4": base & (inc_g >= 45) & (zz > 0.02) & (zz < 0.10) & (grp == 1) & (R26 >= 15),
    "S5": base & (inc_g >= 45) & (zz > 0.02) & (zz < 0.10) & (grp == 1) & morphS,
}
say("sample sizes: " + ", ".join(f"{k} {int(v.sum())}" for k, v in SAMPLES.items()))

gr = np.clip((gm - R_G * ebv) - (rm - R_R * ebv), 0.0, 1.0)
hd_as = S["r_sma50"][gi] / 1.678
w1 = S["flux_w1"][gi]


def model(a0, h, Mroute, G, fh2, hdm, hgm):
    """returns (log Mb, log M*, gN, gobs, valid mask)."""
    DL, DA = dists(zz, h)
    if Mroute == "W1":
        with np.errstate(invalid="ignore", divide="ignore"):
            mW = 22.5 - 2.5 * np.log10(w1) - W1_AB_TO_VEGA
            lms = -0.4 * (mW - 5 * np.log10(DL / (10 * PC)) - MSUN_W1_VEGA) + math.log10(UPS_W1)
    else:
        a, b, off = BELL if Mroute == "Bell" else ZIB
        lms = -0.4 * (rm - R_R * ebv - 5 * np.log10(DL / (10 * PC)) - MSUN_R_AB) + a + b * gr + off
    Ms = 10 ** lms; Mg = gas_mass(lms, G, fh2)
    R = Ras * ARCSEC * DA
    hd = hdm * hd_as * ARCSEC * DA
    gN = (vn2_disc(R, Ms * MSUN, hd) + (vn2_disc(R, Mg * MSUN, hgm * hd) if G != "G0" else 0.0)) / R
    gobs = (Vobs * 1e3) ** 2 / R
    valid = np.isfinite(lms) & np.isfinite(gN) & (gN > 0) & np.isfinite(R) & (hd > 0)
    return np.log10(Ms + Mg), lms, gN, gobs, valid


def stats(x, d, sx, boot=0, seed=1):
    A = float(np.median(d))
    y = x + d
    cxy = float(np.cov(x, y)[0, 1]); vx = float(np.var(x, ddof=1))
    B = cxy / (vx - sx ** 2) - 1 if vx > sx ** 2 else float("nan")
    out = {"N": int(len(d)), "A": A, "B": B, "scatter": float(1.4826 * np.median(np.abs(d - A)))}
    if boot:
        rng = np.random.default_rng(seed)
        bs = [np.median(d[rng.integers(0, len(d), len(d))]) for _ in range(boot)]
        out["sA"] = float(np.std(bs))
    return out


def word(A, B):
    if abs(A) <= T_A and abs(B) <= T_B:
        return "PASSES"
    if abs(A) > 2 * T_A or abs(B) > 2 * T_B:
        return "STILL FAILS"
    return "NO VERDICT"


P0 = dict(h=0.70, Mroute="Bell", G="G1", fh2=0.0, hdm=1.0, hgm=2.0)


def evaluate(a0):
    """as-published numbers for the law and Newton."""
    lmb, lms, gN, gobs, valid = model(a0, **P0)
    m = SAMPLES["S0"] & valid
    res = {}
    for nm, d in (("law", dM_law(gobs, gN, a0)), ("newton", dM_newton(gobs, gN))):
        st = stats(lmb[m], d[m], 0.15, boot=300)
        st["word"] = word(st["A"], st["B"])
        # per-mass-bin medians
        bins = []
        for lo in np.arange(8.5, 11.5, 0.5):
            mb = m & (lmb >= lo) & (lmb < lo + 0.5)
            if mb.sum() >= 10:
                bins.append({"bin": [float(lo), float(lo + 0.5)], "N": int(mb.sum()), "median_dM": float(np.median(d[mb])),
                             "median_dlogV": float(np.median(0.5 * (np.log10(gobs[mb]) - np.log10(
                                 g_law(gN[mb], a0) if nm == "law" else gN[mb]))))})
        st["bins"] = bins
        gm_ = g_law(gN[m], a0) if nm == "law" else gN[m]
        st["scatter_dlogV"] = float(1.4826 * np.median(np.abs(0.5 * np.log10(gobs[m] / gm_) - np.median(0.5 * np.log10(gobs[m] / gm_)))))
        res[nm] = st
    return res, m, lmb, lms, gN, gobs


def required_ml_shift(a0, kind):
    """uniform stellar M/L shift (dex) that brings the as-published median dM to 0 (gas held fixed)."""
    lmb, lms, gN, gobs, valid = model(a0, **P0)
    DL, DA = dists(zz, P0["h"])
    R = Ras * ARCSEC * DA; hd = P0["hdm"] * hd_as * ARCSEC * DA
    Mg = gas_mass(lms, P0["G"], P0["fh2"])
    m = SAMPLES["S0"] & valid
    gNg = vn2_disc(R, Mg * MSUN, P0["hgm"] * hd) / R
    gNs = vn2_disc(R, 10 ** lms * MSUN, hd) / R

    def med(s):
        g = gNs * 10 ** s + gNg
        d = dM_law(gobs, g, a0) if kind == "law" else dM_newton(gobs, g)
        return float(np.median(d[m]))
    lo, hi = -2.0, 2.0
    if med(lo) * med(hi) > 0:
        return float("nan")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if med(lo) * med(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


if MODE in ("NULL", "MUT", "NULLX", "MUTX"):
    # NULLX / MUTX: POST-HOC diagnostic (not frozen; added after NULL bit on B): the twin's true mass is the model
    # mass, and the "estimated" mass carries the frozen 0.15 dex error, so the BCES correction has something to correct.
    a0 = FOOT["canonical"]
    lmb, lms, gN, gobs, valid = model(a0, **P0)
    m = SAMPLES["S0"] & valid
    rng = np.random.default_rng(7)
    gfake = (g_law(gN, a0) if MODE in ("NULL", "NULLX") else gN) * 10 ** (2 * rng.normal(0, 0.06, len(gN)))
    if MODE in ("NULLX", "MUTX"):
        e = rng.normal(0, 0.15, len(gN))
        st = stats((lmb + e)[m], dM_law(gfake, gN * 10 ** e, a0)[m], 0.15, boot=200)
    else:
        st = stats(lmb[m], dM_law(gfake, gN, a0)[m], 0.15, boot=200)
    st["word"] = word(st["A"], st["B"])
    if MODE in ("NULL", "NULLX"):
        ok = st["word"] == "PASSES" and abs(st["A"]) < 0.03 and abs(st["B"]) < 0.05
        say(f"NULL twin (V = V_law x noise): A {st['A']:+.4f}, B {st['B']:+.4f}, word {st['word']} -> "
            f"{'does not bite (OK)' if ok else 'BITES (pipeline wrong)'}")
    else:
        ok = st["word"] != "PASSES"
        say(f"MUT twin (V = V_Newton x noise): law A {st['A']:+.4f}, B {st['B']:+.4f}, word {st['word']} -> "
            f"{'bites (OK)' if ok else 'does NOT bite: no power against Newton'}")
    st["ok"] = ok
    J["twin"] = st
    json.dump(J, open(os.path.join(LANE, f"dtf1_{MODE}.json"), "w"), indent=1)
    open(os.path.join(LANE, f"dtf1_{MODE}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0)

# ------------------------------------------------------------------ footing run
a0 = FOOT[MODE]
say(f"\nFOOTING {MODE}: a0 = {a0:.5e} m/s^2")
res, m0, lmb, lms, gN, gobs = evaluate(a0)
if m0.sum() < 500:
    say(f"only {int(m0.sum())} galaxies in S0: NOT EVALUABLE")
    J["word"] = "NOT EVALUABLE (N < 500)"
for nm in ("law", "newton"):
    st = res[nm]
    say(f"[as published, {nm}] N {st['N']}: A = median dM {st['A']:+.3f} +- {st['sA']:.3f} dex; B {st['B']:+.3f}; "
        f"scatter dM {st['scatter']:.3f} dex, dlogV {st['scatter_dlogV']:.3f} dex -> {st['word']}")
    for b in st["bins"]:
        say(f"    log Mb {b['bin'][0]:.1f}-{b['bin'][1]:.1f}: N {b['N']:5d}  median dM {b['median_dM']:+.3f}  "
            f"median dlogV {b['median_dlogV']:+.3f}")
# context numbers
x = np.log10(Vobs[m0]); y = lmb[m0]
b1 = np.cov(x, y)[0, 1] / np.var(x, ddof=1); b2 = np.var(y, ddof=1) / np.cov(x, y)[0, 1]
bis = (b1 * b2 - 1 + math.sqrt((1 + b1 ** 2) * (1 + b2 ** 2))) / (b1 + b2)
off = float(np.median(y - np.log10((Vobs[m0] * 1e3) ** 4 / (G_SI * a0) / MSUN)))
say(f"classic BTFR at 0.4 R26 (context, not graded): bisector slope {bis:.2f} (law asymptote 4); "
    f"median log Mb - log(V^4/(G a0)) = {off:+.3f} dex; median log V {np.median(x):.3f}; "
    f"median R {np.median((Ras * ARCSEC * dists(zz, 0.7)[1])[m0] / KPC):.2f} kpc; "
    f"median g_obs/a0 {np.median(gobs[m0] / a0):.2f}, g_N/a0 {np.median(gN[m0] / a0):.2f}; "
    f"median gas fraction {np.median(1 - 10 ** (lms[m0] - lmb[m0])):.3f}")
J["context"] = {"btfr_bisector_slope": bis, "btfr_offset_dex": off, "median_logV": float(np.median(x)),
                "median_gobs_over_a0": float(np.median(gobs[m0] / a0)), "median_gN_over_a0": float(np.median(gN[m0] / a0))}
shift = {k: required_ml_shift(a0, k) for k in ("law", "newton")}
say(f"uniform stellar M/L shift for median dM = 0 (as published): law {shift['law']:+.3f} dex, "
    f"Newton {shift['newton']:+.3f} dex")
J["as_published"] = res; J["ml_shift_for_A0"] = shift

# ------------------------------------------------------------------ frozen grid
HS = (0.674, 0.70, 0.73, FOOT_H_NATIVE[MODE])
grid = {"law": [], "newton": []}
cache = {}
for h, Mr_, G, fh2, hdm, hgm in itertools.product(HS, ("Bell", "Zibetti", "W1"), ("G1", "G2", "G3", "G0"), (0.0, 0.3),
                                                   (0.8, 1.0, 1.25), (2.0, 3.0)):
    lmb_, lms_, gN_, gobs_, valid_ = model(a0, h, Mr_, G, fh2, hdm, hgm)
    dl, dn = dM_law(gobs_, gN_, a0), dM_newton(gobs_, gN_)
    for sname, smask in SAMPLES.items():
        mm_ = smask & valid_
        if mm_.sum() < 50:
            continue
        for sx in (0.10, 0.15, 0.20):
            cfg = dict(h=h, M=Mr_, G=G, fh2=fh2, hd=hdm, hg=hgm, S=sname, sx=sx)
            for nm, d in (("law", dl), ("newton", dn)):
                st = stats(lmb_[mm_], d[mm_], sx)
                grid[nm].append({**cfg, "N": st["N"], "A": st["A"], "B": st["B"], "word": word(st["A"], st["B"])})
J["grid_n"] = len(grid["law"])
sep_all = [abs(l["A"] - n["A"]) for l, n in zip(grid["law"], grid["newton"])]
summary = {}
for nm in ("law", "newton"):
    G_ = grid[nm]; w0 = res[nm]["word"]
    words = [g["word"] for g in G_]
    frac = {w: words.count(w) / len(words) for w in ("PASSES", "NO VERDICT", "STILL FAILS")}
    fragile = any(w != w0 for w in words)
    As = np.array([g["A"] for g in G_]); Bs = np.array([g["B"] for g in G_])
    summary[nm] = {"word_P0": w0, "FRAGILE": fragile, "word": w0 + (", FRAGILE" if fragile else ""), "fractions": frac,
                   "A_range": [float(As.min()), float(As.max())], "B_range": [float(np.nanmin(Bs)), float(np.nanmax(Bs))]}
    say(f"\n[grid {nm}] {len(G_)} configs: A {As.min():+.3f} .. {As.max():+.3f}; B {np.nanmin(Bs):+.3f} .. {np.nanmax(Bs):+.3f}; "
        f"words " + ", ".join(f"{k} {v:.3f}" for k, v in frac.items()) + f" -> {summary[nm]['word']}")
    # which single factor moves the word
    for fac in ("h", "M", "G", "fh2", "hd", "hg", "S", "sx"):
        vals = sorted(set(str(g[fac]) for g in G_))
        parts = []
        for v in vals:
            sub = [g for g in G_ if str(g[fac]) == v]
            parts.append(f"{v}: A {np.median([g['A'] for g in sub]):+.3f} B {np.median([g['B'] for g in sub]):+.3f}")
        say(f"    by {fac}: " + "; ".join(parts))
newton_strict = summary["newton"]["word_P0"] == "STILL FAILS" and not summary["newton"]["FRAGILE"]
sep_ok = min(sep_all) > 2 * T_A
frac_power = float(np.mean([(n["word"] == "STILL FAILS") and (s > 2 * T_A) for n, s in zip(grid["newton"], sep_all)]))
power = "power against Newton" if (newton_strict and sep_ok) else (
    f"power against Newton only in part of the grid (fraction {frac_power:.3f})" if frac_power > 0 else "no power against Newton at 0.4 R26")
say(f"\nlaw - Newton separation |A_law - A_N| over the grid: {min(sep_all):.3f} .. {max(sep_all):.3f} dex (needs > {2 * T_A})")
say(f"HEADLINE {MODE}: law {summary['law']['word']}; Newton twin {summary['newton']['word']}; {power}")
J["summary"] = summary; J["power"] = power; J["separation_range"] = [float(min(sep_all)), float(max(sep_all))]
J["grid_law"] = grid["law"]; J["grid_newton"] = grid["newton"]
json.dump(J, open(os.path.join(LANE, f"dtf1_{MODE}.json"), "w"))
open(os.path.join(LANE, f"dtf1_{MODE}.out"), "w").write("\n".join(OUT) + "\n")
say("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")

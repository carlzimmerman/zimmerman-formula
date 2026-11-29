#!/usr/bin/env python3
"""RT20 (FROZEN_CRITERIA.md): LCDM identical-chain prediction for the record's eRASS1 x KiDS-1000 stack, and the data-side
red-team shifts, graded side by side with form B in the outer bins. Reads X7's per-cluster npz and M3A1's bin split; writes only here.
    python3 -I rt20_lcdm_chain.py [--mutate]
kappa = 1/2 and X = 5.41 FITTED (not used here); cold dark energy, never a particle; not theory closed."""
import json, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.integrate import quad
from colossus.cosmology import cosmology
from colossus.halo import concentration, mass_defs, mass_adv
from colossus.lss import bias as hbias
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22")
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
OUT = []; RES = {}; CHK = []
def P(s=""): print(s, flush=True); OUT.append(s)
def check(n, ok, t): CHK.append((n, bool(ok))); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
# ---------------- SI constants
G = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22; PC = 3.0857e16; SIG = MSUN / PC ** 2   # 1 M_sun/pc^2 in kg/m^2
cosmo = cosmology.setCosmology("planck18"); H = cosmo.h
X = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz")); N = len(X["name"])
Mg = np.asarray(X["Mgas500"], float); T3 = np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3])); zc = np.asarray(X["z"], float)
M500 = np.asarray(X["M500"], float) * 1e13          # M_sun, catalogue (h 0.70 convention)
if MUT: M500 = np.random.default_rng(7).permutation(M500)
EDGES = np.logspace(np.log10(0.15), np.log10(3.0), 9); OB = [6, 7]; MB = [3, 4, 5]
HI = {"h0672": 1, "h0686": 2}; HX = {"h0672": 0, "h0686": 1}
# ---------------- data stack, exactly the grader's n (M3A1 nsum): W B (D - leakP)
def wb(h):
    i = HI[h]; W = np.where(X["E"][:, i] < 1e8, 1 / X["E"][:, i] ** 2, 0); B = X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0); return W * B[None, :], W, B
def nvec(h): i = HI[h]; WB, _, _ = wb(h); return WB * (X["D"][:, i] - X["leakP"][:, HX[h], 0])
# ---------------- NFW closed form DeltaSigma (Wright & Brainerd 2000), physical
def nfw_ds(R, M200, c, z):
    rho_c = cosmo.rho_c(z) * H ** 2 * MSUN / (1e-3 * MPC) ** 3     # colossus rho_c in M_sun h^2 / kpc^3 -> kg/m^3
    r200 = (3 * M200 * MSUN / (4 * np.pi * 200 * rho_c)) ** (1 / 3); rs = r200 / c
    dc = 200 / 3 * c ** 3 / (np.log(1 + c) - c / (1 + c)); x = np.asarray(R, float) * MPC / rs
    def g(x):
        x = np.asarray(x, float); o = np.empty_like(x)
        a = x < 1; b = x > 1; e = ~(a | b)
        o[a] = 8 * np.arctanh(np.sqrt((1 - x[a]) / (1 + x[a]))) / (x[a] ** 2 * np.sqrt(1 - x[a] ** 2)) + 4 / x[a] ** 2 * np.log(x[a] / 2) - 2 / (x[a] ** 2 - 1) + 4 * np.arctanh(np.sqrt((1 - x[a]) / (1 + x[a]))) / ((x[a] ** 2 - 1) * np.sqrt(1 - x[a] ** 2))
        o[b] = 8 * np.arctan(np.sqrt((x[b] - 1) / (1 + x[b]))) / (x[b] ** 2 * np.sqrt(x[b] ** 2 - 1)) + 4 / x[b] ** 2 * np.log(x[b] / 2) - 2 / (x[b] ** 2 - 1) + 4 * np.arctan(np.sqrt((x[b] - 1) / (1 + x[b]))) / ((x[b] ** 2 - 1) ** 1.5)
        o[e] = 10 / 3 + 4 * np.log(0.5); return o
    return rs * dc * rho_c * g(x) / SIG
def nfw_ds_num(R, M200, c, z):
    """numerical check: mean Sigma inside R minus Sigma(R), NFW truncated at 50 r200."""
    rho_c = cosmo.rho_c(z) * H ** 2 * MSUN / (1e-3 * MPC) ** 3; r200 = (3 * M200 * MSUN / (4 * np.pi * 200 * rho_c)) ** (1 / 3); rs = r200 / c
    dc = 200 / 3 * c ** 3 / (np.log(1 + c) - c / (1 + c)); rho = lambda r: dc * rho_c / ((r / rs) * (1 + r / rs) ** 2)
    Sig = lambda Rm: 2 * quad(lambda l: rho(np.hypot(Rm, l)), 0, 50 * r200, limit=400)[0]
    Rm = R * MPC; Sm = 2 / Rm ** 2 * quad(lambda r: r * Sig(r), 1e-4 * rs, Rm, limit=200)[0]; return (Sm - Sig(Rm)) / SIG
# ---------------- linear two-halo DeltaSigma per unit bias, physical, on a z grid
RG = np.logspace(-2, np.log10(3.5), 120)
def ds_lin(z):
    rho_m = cosmo.rho_m(z) * H ** 2 * MSUN / (1e-3 * MPC) ** 3   # physical mean matter density, kg/m^3
    def xi(r_phys_mpc): return cosmo.correlationFunction(r_phys_mpc * (1 + z) * H, z)   # comoving Mpc/h argument
    Sig = np.array([2 * quad(lambda l: xi(np.hypot(R, l)), 0, 100.0, limit=200)[0] for R in RG]) * rho_m * MPC / SIG
    cum = np.concatenate([[0], np.cumsum(0.5 * (Sig[1:] * RG[1:] + Sig[:-1] * RG[:-1]) * np.diff(RG))]); cum += Sig[0] * RG[0] ** 2 / 2
    return Sig, 2 * cum / RG ** 2 - Sig
ZG = np.linspace(0.05, 0.5, 10); DSL = np.array([ds_lin(z)[1] for z in ZG])
def ds2h_unit(R, z):
    iz = np.interp(z, ZG, np.arange(len(ZG))); i0 = int(min(np.floor(iz), len(ZG) - 2)); t = iz - i0
    return np.interp(R, RG, (1 - t) * DSL[i0] + t * DSL[i0 + 1])
# ---------------- per-cluster model in each bin (area-weighted mean over the annulus)
SUB = [np.linspace(EDGES[b], EDGES[b + 1], 9) for b in range(8)]
def model(cm="duffy08", cfac=1.0, mfac=1.0, comb="sum", twoh=True):
    out = np.zeros((N, 8)); m2 = np.zeros(N)
    for i in range(N):
        z = zc[i]; Mh = M500[i] * mfac * H
        M200h, _, c200 = mass_adv.changeMassDefinitionCModel(Mh, z, "500c", "200c", c_model=cm)
        c = c200 * cfac; M200 = M200h / H; m2[i] = M200
        M200m_h = mass_defs.changeMassDefinition(M200h, c, z, "200c", "200m")[0]; b = hbias.haloBias(M200m_h, z, "200m", model="tinker10")
        for k in range(8):
            R = SUB[k]; one = nfw_ds(R, M200, c, z); two = b * ds2h_unit(R, z) if twoh else 0 * R
            v = one + two if comb == "sum" else np.maximum(one, two)
            out[i, k] = np.sum(v * R) / np.sum(R)
    return out, m2
# ---------------- checks K2, K3
Rk = np.array([0.5, 1.0, 2.0, 3.0]); a_ = nfw_ds(Rk, 5e14, 4.0, 0.3); b_ = np.array([nfw_ds_num(r, 5e14, 4.0, 0.3) for r in Rk]); dk2 = float(np.max(np.abs(a_ / b_ - 1)))
check("K2", dk2 <= 0.01, f"closed-form NFW DeltaSigma vs numerical, M200 5e14, c 4, z 0.3, R 0.5-3 Mpc: max rel diff {dk2:.4f} (values {np.round(a_, 2).tolist()})")
M3m = 10 ** 14.44; z3 = 0.30; Mh = M3m * H; c_ = concentration.concentration(Mh, "200c", z3, model="duffy08")
bb = hbias.haloBias(mass_defs.changeMassDefinition(Mh, c_, z3, "200c", "200m")[0], z3, "200m", model="tinker10"); d2h = bb * ds2h_unit(np.array([1.42, 2.0, 3.0]), z3)
check("K3", np.all((d2h / np.array([1.29, 1.44, 1.60]) > 1 / 1.5) & (d2h / np.array([1.29, 1.44, 1.60]) < 1.5)), f"two-halo at M3's median (lg M200 14.44, z 0.30): b {bb:.2f}, DS_2h {np.round(d2h, 2).tolist()} at 1.42, 2, 3 Mpc against DR6's 1.29, 1.44, 1.60")
RES["K"] = dict(K2=dk2, K3_b=float(bb), K3_ds2h=d2h.tolist())
# ---------------- variants
VAR = {"centre: duffy08, sum": dict(), "diemer19": dict(cm="diemer19"), "c x 0.7": dict(cfac=0.7), "c x 1.3": dict(cfac=1.3),
       "max(1h, 2h)": dict(comb="max"), "no 2h": dict(twoh=False), "M500 x 10^-0.1": dict(mfac=10 ** -0.1), "M500 x 10^+0.1": dict(mfac=10 ** 0.1)}
if MUT: VAR = {"centre: duffy08, sum": dict()}
MOD = {k: model(**v) for k, v in VAR.items()}
MB3 = json.load(open(os.path.join(RB, "M3A1_outer_key_audit", "m3a1_results.json")))["stability"]
SEL = {"M3": T3 == 2, "M2": T3 == 1, "M1": T3 == 0, "Mall": np.ones(N, bool)}
rng = np.random.default_rng(20261119)
def stack(nv, WB, mod, sel, bins):
    I = np.where(sel)[0]; d = nv[I][:, bins].sum() / WB[I][:, bins].sum(); m = (WB[I] * mod[I])[:, bins].sum() / WB[I][:, bins].sum()
    iB = rng.integers(0, len(I), (3000, len(I))); J = I[iB]
    db = nv[J][:, :, bins].sum((1, 2)) / WB[J][:, :, bins].sum((1, 2)); mb = (WB[J] * mod[J])[:, :, bins].sum((1, 2)) / WB[J][:, :, bins].sum((1, 2))
    return d, m, float(np.std(db - mb, ddof=1)), float(np.std(db, ddof=1))
P("RT20: LCDM identical chain on the record's eRASS1 x KiDS-1000 stack (h 0.672 / 0.686 distances; W B (D - leak) weights); kappa = 1/2 FITTED; not theory closed")
TAB = {}
for h in ("h0672", "h0686"):
    nv = nvec(h); WB, _, B = wb(h)
    for vn, (mod, m2) in MOD.items():
        for sn, sel in SEL.items():
            for bn, bins in (("bin7 2.06-3", [7]), ("bin6 1.42-2.06", [6]), ("OUTER 1.42-3", OB), ("MID 0.46-1.42", MB)):
                d, m, s, sd = stack(nv, WB, mod, sel, bins); TAB[(h, vn, sn, bn)] = dict(data=d, lcdm=m, s=s, s_data=sd, Z_L=(d - m) / sd, dex=float(np.log10(d / m)))
    P(f"\n{h}: boost B {np.round(B, 3).tolist()}")
    for vn in MOD:
        r = [TAB[(h, vn, "M3", bn)] for bn in ("bin6 1.42-2.06", "bin7 2.06-3", "OUTER 1.42-3", "MID 0.46-1.42")]
        P(f"  M3 {vn:22s}: " + "; ".join(f"{bn.split()[0]} data {x['data']:.1f} +- {x['s_data']:.1f}, LCDM {x['lcdm']:.1f}, log(d/L) {x['dex']:+.3f}, Z_L {x['Z_L']:+.2f}" for bn, x in zip(("bin6", "bin7", "OUTER", "MID"), r)))
    m2 = MOD["centre: duffy08, sum"][1]; P(f"  M3 median M200c {np.median(m2[SEL['M3']]):.3e} M_sun; median z {np.median(zc[SEL['M3']]):.3f}")
    for sn in ("M1", "M2", "Mall"):
        x = TAB[(h, "centre: duffy08, sum", sn, "OUTER 1.42-3")]; P(f"  {sn} OUTER centre: data {x['data']:.1f} +- {x['s_data']:.1f}, LCDM {x['lcdm']:.1f}, log(d/L) {x['dex']:+.3f}, Z_L {x['Z_L']:+.2f}")
# ---------------- form B in the same units (pred / A from M3A1's bin split, f* 0.034 and 0.0615)
P("\nForm B against LCDM in the same bins (form B = data x pred / A from M3A1's split; Z with the data's bootstrap s)")
FB = {}
for f in ("0.034", "0.0615"):
    for h in ("h0672", "h0686"):
        bs = MB3[f"{f}|{h}"]["bins"]
        for b in ("6", "7"):
            A_, pr, zr = bs[b]; x = TAB[(h, "centre: duffy08, sum", "M3", "bin7 2.06-3" if b == "7" else "bin6 1.42-2.06")]
            fbv = x["data"] * pr / A_; FB[(f, h, b)] = dict(formB=fbv, data=x["data"], lcdm=x["lcdm"], gap_formB_dex=float(np.log10(A_ / pr)), gap_lcdm_dex=x["dex"], Z_formB_M3A1=zr, Z_L=x["Z_L"])
            P(f"  f* {f} {h} bin {b}: data {x['data']:.1f}, form B {fbv:.1f} (log d/B {np.log10(A_ / pr):+.3f}, Z {zr:+.2f}), LCDM {x['lcdm']:.1f} (log d/L {x['dex']:+.3f}, Z_L {x['Z_L']:+.2f})")
# ---------------- E2 selection / projection boost bracket, applied identically
P("\nE2 selection boost b_sel on the data (data / (1 + b)); bins 6-7 get b, MID gets b / 2; s scales with the data")
E2 = {}
for bsel in (0.0, 0.05, 0.10, 0.20, 0.30):
    rows = []
    for f in ("0.034", "0.0615"):
        for h in ("h0672", "h0686"):
            A_, pr, zr = MB3[f"{f}|{h}"]["bins"]["7"]; s7 = (A_ - pr) / zr; A2 = A_ / (1 + bsel); z7 = (A2 - pr) / (s7 / (1 + bsel))
            x = TAB[(h, "centre: duffy08, sum", "M3", "bin7 2.06-3")]; zl = (x["data"] / (1 + bsel) - x["lcdm"]) / (x["s_data"] / (1 + bsel)); rows.append((f, h, z7, zl))
    E2[bsel] = rows; P(f"  b {bsel:.2f}: bin 7 form B Z " + " ".join(f"{r[2]:+.2f}" for r in rows) + "; LCDM Z_L " + " ".join(f"{r[3]:+.2f}" for r in rows[:2]))
RES["tab"] = {"|".join(k): v for k, v in TAB.items()}; RES["formB"] = {"|".join(k): v for k, v in FB.items()}; RES["E2"] = {str(k): v for k, v in E2.items()}
if MUT:
    x = TAB[("h0672", "centre: duffy08, sum", "M3", "bin7 2.06-3")]; P(f"MUTATE (M500 shuffled): M3 bin7 LCDM {x['lcdm']:.2f}")
RES["checks"] = CHK
json.dump(RES, open(os.path.join(HERE, f"rt20_results{TAG}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"rt20{TAG}.out"), "w").write("\n".join(OUT) + "\n")

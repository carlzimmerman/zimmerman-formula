#!/usr/bin/env python3
"""DCS1 galaxy rows (FROZEN_CRITERIA.md section 3): G10a SPARC (PD1 / QX8 grader as RVL1 runs it, algebraic law like for
like, line 0.0660) and the KiDS isolated-lens RAR in four stellar-mass bins (Brouwer et al. 2021 Fig 9, full covariance).
Readings: L-all g = f(g_bar + g_dust), L-bar g = f(g_bar) + g_dust, f(g) = g/2 + sqrt(g^2/4 + a0 g).
Halos: P (NFW, M200 = (1 + X) M_b, Duffy c, h 0.7, truncated at R200), R1 (record's LCDM abundance-matching halo,
RVL1's halo_add; SPARC only), U (information: X M_b uniform inside r_ta). MUTATE: dust x 0 returns law-only exactly.
    python3 -B dcs1_gal.py      -> dcs1_gal.json / dcs1_gal.out (exit 0 iff controls pass)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
import numpy as np
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []; RES = dict(lane="DCS1", part="galaxy rows", controls={}, G10a={}, KiDS={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FEET = ("canonical", "alt")
X = 5.41; G = 6.6743e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC
H0 = 70.0; OM = 0.315; OMB = 0.0493
def rhoc_kpc(z): Hz = H0 * 1e3 / MPC * math.sqrt(OM * (1 + z) ** 3 + 1 - OM); return 3 * Hz ** 2 / (8 * math.pi * G) * KPC ** 3 / MSUN
def m_nfw(y): y = np.asarray(y, float); return np.log1p(y) - y / (1 + y)
def f_law(g, a0): g = np.maximum(np.asarray(g, float), 0.0); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * g)
def M_dust_P(R_kpc, Mb, z):
    """dust mass (Msun) inside R (kpc) for halo P; Mb scalar or array (broadcast)."""
    Mb = np.asarray(Mb, float); M200 = (1 + X) * Mb; c = 5.71 * (M200 / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47
    R200 = (3 * M200 / (4 * math.pi * 200 * rhoc_kpc(z))) ** (1 / 3); rs = R200 / c
    return X * Mb * m_nfw(np.minimum(R_kpc, R200) / rs) / m_nfw(c)
def M_dust_U(R_kpc, Mb):
    Mb = np.asarray(Mb, float); rho_ta = 9 * math.pi ** 2 / 16 * (1 + X) * OMB * rhoc_kpc(0.0)
    rta = (3 * (1 + X) * Mb / (4 * math.pi * rho_ta)) ** (1 / 3); return X * Mb * np.minimum(R_kpc / rta, 1.0) ** 3
OK = True
def check(name, ok, val):
    global OK; OK &= bool(ok); RES["controls"][name] = dict(ok=bool(ok), val=val); P(f"  check {name}: {val} -> {'PASS' if ok else 'FAIL'}")

# ============================================================== G10a: QX8 grader (RVL1's loading, algebraic law)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
_cwd = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as C                                                                  # noqa: E402
os.chdir(_cwd); LC = C.LC
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8                                                                       # noqa: E402
sys.argv = a_
GALS = Q8.load_sparc(); UPS = np.asarray(Q8.UPS, float)
def pooled(lgp_of):
    wr2 = wr = ws = 0.0
    for i, q in enumerate(GALS):
        lgp = lgp_of(i, q); OKm, W = q["OK"], q["W"]; r = np.where(OKm, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OKm, W[:, None], 0.0)
        a2 = (Wm * r * r).sum(0); a1 = (Wm * r).sum(0); a0_ = Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0_, 1e-300))); wr2 += a2[k]; wr += a1[k]; ws += a0_[k]
    return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
def Mb_nodes(q): return (UPS * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9                         # Msun per node
def gd_P(q, mult=1.0): Rk = q["R"][:, None]; return mult * G * M_dust_P(Rk, Mb_nodes(q)[None, :], 0.0) * MSUN / q["Rm"][:, None] ** 2
def gd_U(q): Rk = q["R"][:, None]; return G * M_dust_U(Rk, Mb_nodes(q)[None, :]) * MSUN / q["Rm"][:, None] ** 2
def gd_R1(q):
    lMs = math.log10(max(0.5 * q["meta"]["L36"] * 1e9, 1e3)); lM = float(np.interp(lMs, LC["REL_F"]["R1"], LC["LMG"])); c = 10 ** float(LC["logc_DM"](lM, "200"))
    Me = LC["Mhalo_enc"](q["R"], lM, c, "200", "NFW"); return (G * Me * MSUN / q["Rm"] ** 2)[:, None] * np.ones((1, len(UPS)))
def lg(g): return np.log10(np.maximum(g, 1e-300))
P("G10a: PD1 / QX8 SPARC grader (175 galaxies, Upsilon nodes refit, pooled weighted rms; algebraic law; line 0.0660)")
for f in FEET:
    a0 = A0[f]; base = pooled(lambda i, q: lg(f_law(q["GB"], a0)))
    ref = {"canonical": 0.0541, "alt": 0.0537}[f]
    check(f"K0_G10a_formB_algebraic_{f}", abs(base["rms"] - ref) <= 1e-4, f"{base['rms']:.5f} vs RVL1 {ref}")
    mut = pooled(lambda i, q: lg(f_law(q["GB"] + gd_P(q, 0.0), a0)))
    check(f"MUTATE_G10a_dust_x0_{f}", abs(mut["rms"] / base["rms"] - 1) <= 1e-12, f"{mut['rms']:.10f} vs {base['rms']:.10f}")
    row = dict(law_only=base)
    for nm, gd in (("P", gd_P), ("R1", gd_R1), ("U", gd_U)):
        rA = pooled(lambda i, q: lg(f_law(np.maximum(q["GB"], 0) + gd(q), a0)))
        rB = pooled(lambda i, q: lg(f_law(q["GB"], a0) + gd(q)))
        for rr in (rA, rB): rr["word"] = "PASSES" if rr["rms"] <= 0.0660 else "FAILS"
        row[f"{nm}_Lall"] = rA; row[f"{nm}_Lbar"] = rB
        P(f"  [{f}] halo {nm}: L-all rms {rA['rms']:.4f} mean {rA['mean']:+.4f} {rA['word']}; L-bar rms {rB['rms']:.4f} mean {rB['mean']:+.4f} {rB['word']}   (law only {base['rms']:.4f} {base['mean']:+.4f})")
    # information: dust / baryon mass at the last measured radius for halo P at Upsilon 0.5
    fr = [float(M_dust_P(q["R"][-1], (0.5 * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9, 0.0) / ((0.5 * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9)) for q in GALS]
    row["info_dust_over_Mb_at_Rlast_P_U05"] = dict(median=float(np.median(fr)), p16=float(np.percentile(fr, 16)), p84=float(np.percentile(fr, 84)))
    RES["G10a"][f] = row
P(f"  info: halo P dust / M_b inside R_last (Upsilon 0.5): median {RES['G10a']['canonical']['info_dust_over_Mb_at_Rlast_P_U05']['median']:.3f}")

# ============================================================== KiDS isolated-lens RAR, four stellar-mass bins
P(""); P("KiDS-1000 isolated-lens RAR, Brouwer et al. 2021 Fig 9 (4 stellar-mass bins, full covariance)")
DL = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
Gpc, PCm = 4.517e-30, 3.0857e16; fac = 4 * Gpc * PCm
LMIN = [8.5, 10.3, 10.6, 10.8]; LM = np.array([9.9, 10.45, 10.7, 10.9]) + math.log10(1.4); ZK = 0.25
gb, go, bi = [], [], []
for b in range(4):
    a = np.loadtxt(os.path.join(DL, f"Fig-9_RAR-KiDS-isolated_Massbin-{b + 1}.txt"), comments="#")
    gb.append(a[:, 0]); go.append(fac * a[:, 1] / a[:, 4]); bi.append(np.full(len(a), b))
gb, go, bi = np.concatenate(gb), np.concatenate(go), np.concatenate(bi); n = len(gb)
cv = np.loadtxt(os.path.join(DL, "Fig-9_RAR-KiDS-isolated_Massbins_covmatrix.txt"), comments="#")
idx = {}
for k in range(n): idx[(LMIN[bi[k]], round(math.log10(gb[k]), 3))] = k
Cm = np.zeros((n, n)); hit = 0
for row in cv:
    i = idx[(row[0], round(math.log10(row[2]), 3))]; j = idx[(row[1], round(math.log10(row[3]), 3))]; Cm[i, j] = fac ** 2 * row[4] / row[6]; hit += 1
check("K0_KiDS_cov_complete_symmetric", hit == n * n and np.allclose(Cm, Cm.T), f"{hit} entries, n {n}")
Ci = np.linalg.inv(Cm)
Mb_k = 10 ** LM[bi]; r_k = np.sqrt(G * Mb_k * MSUN / gb) / KPC                           # kpc, point baryons
gdP = G * M_dust_P(r_k, Mb_k, ZK) * MSUN / (r_k * KPC) ** 2; gdU = G * M_dust_U(r_k, Mb_k) * MSUN / (r_k * KPC) ** 2
def chi(m): r = go - m; return float(r @ Ci @ r)
from scipy.stats import chi2 as CHI2
LINE = float(CHI2.ppf(0.9973, n)); RES["KiDS"]["line"] = LINE; RES["KiDS"]["n"] = n; RES["KiDS"]["r_kpc_range"] = [float(r_k.min()), float(r_k.max())]
P(f"  {n} points; radii {r_k.min():.1f} - {r_k.max():.0f} kpc; line chi2(99.73 %, {n}) = {LINE:.2f}")
for f in FEET:
    a0 = A0[f]; c0 = chi(f_law(gb, a0)); cm = chi(f_law(gb + 0.0 * gdP, a0))
    check(f"MUTATE_KiDS_dust_x0_{f}", abs(cm / c0 - 1) <= 1e-12, f"{cm:.10f} vs {c0:.10f}")
    row = dict(law_only=dict(chi2=c0, word="PASSES" if c0 <= LINE else "FAILS"))
    for nm, gd in (("P", gdP), ("U", gdU)):
        for rd, m in (("Lall", f_law(gb + gd, a0)), ("Lbar", f_law(gb, a0) + gd)):
            c = chi(m); w = "PASSES" if (c <= LINE and c - c0 <= 9) else "FAILS"
            lr = np.log10(m / f_law(gb, a0)); row[f"{nm}_{rd}"] = dict(chi2=c, dchi2=c - c0, word=w, max_lift_dex=float(lr.max()), median_lift_dex=float(np.median(lr)))
            P(f"  [{f}] halo {nm} {rd}: chi2 {c:.2f} (law only {c0:.2f}; Delta {c - c0:+.2f}); lift over law median {np.median(lr):+.3f} max {lr.max():+.3f} dex -> {w}")
    RES["KiDS"][f] = row
P(""); P(f"controls: {'ALL PASS' if OK else 'SOME FAIL'}")
json.dump(RES, open(os.path.join(HERE, "dcs1_gal.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "dcs1_gal.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if OK else 1)

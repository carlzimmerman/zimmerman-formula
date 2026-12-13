#!/usr/bin/env python3
"""QW7_HYDROSTATIC_FLUID D5 (post-freeze, information only, moves no word): H5 KiDS and H8 MW re-read with FINITE baryon profiles.
The frozen inputs are point masses. Their potential is infinitely deep, and an isothermal fluid's density is exponential in depth, so the
frozen H5/H8 read the point singularity, not the galaxy. Here each is a Hernquist sphere of the same mass with a = G M / v_Phi^2.
v_Phi is taken from CCC1's SLACS line, log v_Phi = alpha + beta log M_* (ccc1_main.json, gate.slacs_line), at M_* = M_b / 1.4 for the
KiDS bins (CCC1's convention, M_b = 1.4 M_*) and at M_* = 5e10 Msun for the Milky Way.
    nice -n 15 python3 -I -B hsf_galaxy_fix.py    -> hsf_galaxy_fix.json / .out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, math, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); sys.path.insert(0, HERE)
from hsf_solver import hsf_fluid, hsf_rta, hsf_rhoinf, HSF_G, HSF_MSUN
KPC = 3.0856775814913673e19; OUT = []; RES = {}
def P(s): print(s, flush=True); OUT.append(s)
MJ = json.load(open(os.path.join(HERE, "hsf_main.json"))); CJ = json.load(open(os.path.join(REPO, "closure_2026_12_11", "CCC1_core_concentrated_cold", "ccc1_main.json")))
alp, bet = CJ["gate"]["slacs_line"]["alpha"], CJ["gate"]["slacs_line"]["beta"]
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def flaw(g, a0): g = np.maximum(g, 0.0); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * g)
# KiDS (CCC1's Brouwer Fig 9 grader, rebuilt as in hsf_main.py)
DL = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar"); Gpc, PCm = 4.517e-30, 3.0857e16; fac = 4 * Gpc * PCm
LMIN = [8.5, 10.3, 10.6, 10.8]; LM = np.array([9.9, 10.45, 10.7, 10.9]) + math.log10(1.4)
gbk, gok, bik = [], [], []
for b in range(4):
    a_ = np.loadtxt(os.path.join(DL, f"Fig-9_RAR-KiDS-isolated_Massbin-{b + 1}.txt"), comments="#"); gbk.append(a_[:, 0]); gok.append(fac * a_[:, 1] / a_[:, 4]); bik.append(np.full(len(a_), b))
gbk, gok, bik = np.concatenate(gbk), np.concatenate(gok), np.concatenate(bik); nk = len(gbk)
cv = np.loadtxt(os.path.join(DL, "Fig-9_RAR-KiDS-isolated_Massbins_covmatrix.txt"), comments="#"); idx = {(LMIN[bik[k]], round(math.log10(gbk[k]), 3)): k for k in range(nk)}
Cm = np.zeros((nk, nk))
for row in cv: Cm[idx[(row[0], round(math.log10(row[2]), 3))], idx[(row[1], round(math.log10(row[3]), 3))]] = fac ** 2 * row[4] / row[6]
Ci = np.linalg.inv(Cm); rk = np.sqrt(HSF_G * 10 ** LM[bik] * HSF_MSUN / gbk)
def hern_a(Mb_msun): v = 10 ** (alp + bet * math.log10(Mb_msun / 1.4)) * 1e3; return HSF_G * Mb_msun * HSF_MSUN / v ** 2, v / 1e3
def kchi(f, cs, eps):
    a0 = A0[f]; gc = np.zeros(nk); st = {}; info = []
    for b in range(4):
        Mb_ = 10 ** LM[b] * HSF_MSUN; a, v = hern_a(10 ** LM[b]); rr = np.geomspace(1e-3 * KPC, 20 * 3.0857e22, 600); Mbr = Mb_ * rr ** 2 / (rr + a) ** 2
        Mf, s = hsf_fluid(rr, Mbr, a0, cs * 1e3, hsf_rhoinf(eps, 0), hsf_rta(Mb_, 0), Mbt=Mb_); st[s] = st.get(s, 0) + 1
        m = bik == b; gc[m] = HSF_G * np.interp(np.log(rk[m]), np.log(rr), Mf) / rk[m] ** 2; info.append(dict(bin=b, a_kpc=a / KPC, vphi=v, status=s))
    r = gok - (flaw(gbk, a0) + gc); return float(r @ Ci @ r), st, info, float(np.max(gc / flaw(gbk, a0)))
def mw(f, cs, eps):
    Mb_ = 6.0e10 * HSF_MSUN; v = 10 ** (alp + bet * math.log10(5e10)) * 1e3; a = HSF_G * Mb_ / v ** 2; v /= 1e3   # v_Phi at M_* = 5e10 on the line
    rr = np.geomspace(0.01 * KPC, 5 * 3.0857e22, 3000); Mbr = Mb_ * rr ** 2 / (rr + a) ** 2
    Mf, s = hsf_fluid(rr, Mbr, A0[f], cs * 1e3, hsf_rhoinf(eps, 0), hsf_rta(Mb_, 0), Mbt=Mb_)
    rho = np.gradient(Mf, rr) / (4 * math.pi * rr ** 2); zz = np.linspace(-1.1, 1.1, 441) * KPC; rz = np.sqrt((8.2 * KPC) ** 2 + zz ** 2)
    TR = getattr(np, "trapezoid", None) or np.trapz
    return float(TR(np.interp(np.log(rz), np.log(rr), rho), zz)) / HSF_MSUN * (3.0857e16) ** 2, s, a / KPC, v
P("QW7_HYDROSTATIC_FLUID D5 (information only): KiDS and MW with finite Hernquist baryons, a = G M / v_Phi^2 on CCC1's SLACS line.")
for f in ("canonical", "alt"):
    k0 = MJ["H"][f"H5_law|{f}"]
    for tag, (cs, eps) in (("primary", (MJ["fit"][f]["cs_kms"], MJ["fit"][f]["eps"])), ("P-LYA", (MJ["plya"][f]["cs_kms"], MJ["plya"][f]["eps"])) if f in MJ.get("plya", {}) else (None, None)):
        if tag is None: continue
        k, st, info, gmax = kchi(f, cs, eps); sm, s, a_mw, v_mw = mw(f, cs, eps)
        RES[f"{f}|{tag}"] = dict(cs=cs, eps=eps, H5=dict(chi2=k, dchi2=k - k0, passes=bool(k - k0 <= 9), status=st, bins=info, max_gfluid_over_glaw=gmax),
                                 H8=dict(dSigma=sm, passes=bool(sm <= 2.2), status=s, a_kpc=a_mw, vphi=v_mw))
        P(f"[{f} {tag}] c_s {cs:.1f} eps {eps:.4e}: H5 KiDS chi2 {k:.3f} (d {k - k0:+.3f}) {'PASS' if k - k0 <= 9 else 'FAIL'} {st} max g_f/g_law {gmax:.3e}; "
          f"H8 MW dSigma {sm:.3f} Msun/pc^2 {'PASS' if sm <= 2.2 else 'FAIL'} ({s}; a {a_mw:.2f} kpc, v_Phi {v_mw:.0f})")
json.dump(RES, open(os.path.join(HERE, "hsf_galaxy_fix.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "hsf_galaxy_fix.out"), "w").write("\n".join(OUT) + "\n")

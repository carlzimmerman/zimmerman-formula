#!/usr/bin/env python3
"""RGT1 local rows for form B-T (n 0.7, T* = 10^(-25.375)): G1 (Sun's quadrupole, template + S' parts, signed, one
convention T_zz = d_z^2 Phi_x), G3 (planets with the S' l = 0 term; Newtonian-limit PPN), G6 (Pal 4: field-change bound
on PAL1's AQUAL column), G16 (disc field-change bound); controls C-A, C-S' (TWA1 A1 reproduction, l = 0 Gauss check).
    nice -n 15 python3 -I -B rgt1_local.py [--sp-flip]   -> rgt1_local[_MUTATE].out / .json
kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Adopts nothing."""
import os, sys, json, math
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, HERE)
from rgt1_tss1 import WQ, dWQ, sp_terms, nu, G_SI, MSUN, T_HOST
FLIP = "--sp-flip" in sys.argv; SGN = -1.0 if FLIP else 1.0
N, TS = 0.7, 10 ** (-203 / 8); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
HEES, PARK, GCAS, AU, PC = 9.0e-27, 5.2e-27, 2.32e-10, 1.495978707e11, 3.0856775814913673e16
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
out = []; RES = dict(n=N, Tstar=TS, flip=FLIP, checks={})
def P(s): print(s, flush=True); out.append(s)
def chk(k, ok, msg): RES["checks"][k] = dict(ok=bool(ok), msg=msg); P(f"{k} {'PASS' if ok else 'FAIL'}: {msg}")
def ge_of(gobs, a0): return a0 * brentq(lambda y: y * float(nu(y)) - gobs / a0, 1e-9, gobs / a0)
def S(K, n=N, T=TS): return 1 / (1 + (K / T) ** n)
def Sp(K, n=N, T=TS): u = (K / T) ** n; return -n * u / K / (1 + u) ** 2
TH = np.linspace(0, np.pi, 1441); C_, S_ = np.cos(TH), np.sin(TH); tr = getattr(np, "trapezoid", None) or np.trapz
def tzz_template(f, n=N, T=TS, lo=300.0, hi=300.0, nr=2401):
    """(1/4pi) Int S(K) (nu - 1) grad Phi_N . grad k d^3x, k = (3cos^2 - 1)/r^3, grad Phi_N = gs r_hat - ge z_hat (Sun pulls
    inward, MW Newtonian field ge along z), the uniform (nu_e - 1) part subtracted (zero on every shell)."""
    a0 = A0[f]; ge = ge_of(GCAS, a0); rs = (2 * G_SI * MSUN / T) ** (1 / 3); rg = np.geomspace(rs / lo, rs * hi, nr); v = []
    nue = float(nu(ge / a0))
    for r in rg:
        gs = G_SI * MSUN / r ** 2; gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_); m1 = nu(gm / a0) - 1
        Vr = m1 * gs - (m1 - (nue - 1)) * ge * C_; Vt = (m1 - (nue - 1)) * ge * S_          # grad Phi_N minus the uniform part, x (nu-1)
        dk_r = -3 * (3 * C_ ** 2 - 1) / r ** 4; dk_t = -6 * C_ * S_ / r ** 4
        v.append(S(2 * G_SI * MSUN / r ** 3 + T_HOST, n, T) * tr((Vr * dk_r + Vt * dk_t) * 2 * np.pi * S_, TH) * r ** 2)
    return tr(np.array(v), rg) / (4 * np.pi)
def tzz_sp(f, n=N, T=TS, lo=300.0, hi=300.0, nr=2401):
    """TWA1 A1's integral: (1/4pi)(1/2) Int S'(K) [Int (36 sin^2 - 24) W_Q(|g|) 2pi sin dth] r^-3 dr."""
    a0 = A0[f]; ge = ge_of(GCAS, a0); rs = (2 * G_SI * MSUN / T) ** (1 / 3); rg = np.geomspace(rs / lo, rs * hi, nr); v = []
    for r in rg:
        gs = G_SI * MSUN / r ** 2; gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_)
        v.append(Sp(2 * G_SI * MSUN / r ** 3 + T_HOST, n, T) * tr((36 * S_ ** 2 - 24) * WQ(gm, a0) * 2 * np.pi * S_, TH) / r ** 3)
    return tr(np.array(v), rg) / (8 * np.pi)
TSSJ = json.load(open(os.path.join(REPO, "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_sun_add1.json")))
MYSUN = json.load(open(os.path.join(HERE, "rgt1_tss1_sun_add1.json")))
# ---------------- C-S': TWA1 A1's n = 1 canonical 4.22e-26 term (0.781 x Park) with this lane's integral
ts1 = tzz_sp("canonical", 1.0, 4.22e-26); r1 = 1.5 * abs(ts1) / PARK
chk("C_Sp_TWA1", abs(r1 / 0.781 - 1) <= 0.01, f"n 1, canonical 4.22e-26: S' term {r1:.4f} x Park (TWA1 A1 0.781, line 1 %); T_zz sign {np.sign(ts1):+.0f}")
# ---------------- C-S' l = 0: dC/dr + 3C/r against a Gauss-law integral of -(1/2) d_i d_j M_ij (A = C, B = -3C), no external field
a0 = A0["canonical"]; rr = np.geomspace(2e3 * AU, 2e5 * AU, 80001); Mv = np.full(rr.size, MSUN)
from scipy.interpolate import CubicSpline as _CS
import rgt1_tss1 as _R
_sp = _CS(np.log(_R._YS), _R._CUM)                       # smooth W_Q for the finite-difference side of this check only
Wv = a0 ** 2 * _sp(np.log(G_SI * MSUN / rr ** 2 / a0)); Cv = Sp(2 * G_SI * MSUN / rr ** 3 + T_HOST) * Wv / 3
A_, B_ = Cv, -3 * Cv; lapA = np.gradient(rr ** 2 * np.gradient(A_, rr), rr) / rr ** 2; ddB = np.gradient(np.gradient(rr ** 2 * B_, rr), rr) / rr ** 2
src = -0.5 * (lapA + ddB); enc = np.concatenate([[0], np.cumsum(0.5 * (src[1:] * rr[1:] ** 2 + src[:-1] * rr[:-1] ** 2) * np.diff(rr))])
gauss = (enc + (-0.5) * (rr[0] ** 2 * np.gradient(A_, rr)[0] + np.gradient(rr ** 2 * B_, rr)[0])) / rr ** 2   # + inner-boundary flux
form = sp_terms(Mv, rr, a0, 0.0, N, TS); sel = slice(8000, 72000)
e = float(np.max(np.abs(gauss[sel] - form[sel])) / np.max(np.abs(form[sel])))
chk("C_Sp_l0", e <= 1e-3, f"l = 0 formula dC/dr + 3C/r vs Gauss integral of the double divergence: max rel {e:.1e} (line 1e-3)")
# ---------------- G1
RES["G1"] = {}
for f in A0:
    k = [k for k in TSSJ["points"] if k.startswith(f"{f}|0.7|") and abs(float(k.split("|")[2]) / TS - 1) < 1e-12][0]
    stored = TSSJ["points"][k]["park"]; mine_ctl = MYSUN["points"][k]["park"]
    tA = tzz_template(f); tA2 = tzz_template(f, lo=1000.0, hi=1000.0, nr=4001); tB = SGN * tzz_sp(f); tB2 = SGN * tzz_sp(f, lo=1000.0, hi=1000.0, nr=4001)
    qa = 1.5 * abs(tA) / PARK; qb = 1.5 * abs(tB) / PARK; tot = 1.5 * abs(tA + tB); conv = max(abs(tA2 / tA - 1), abs(tB2 / tB - 1))
    chk(f"C_A_{f}", abs(qa / stored - 1) <= 0.02 and conv <= 1e-3, f"template |Q2| by the direct integral {qa:.4f} x Park vs TSS1 stored {stored:.4f} (rel {qa / stored - 1:+.2e}, line 2 %); range check {conv:.1e} (line 1e-3)")
    al = "ALIGNED" if np.sign(tA) == np.sign(tB) else "OPPOSED"
    w = "PASSES" if tot <= PARK else "FAILS"
    RES["G1"][f] = dict(Tzz_template=tA, Tzz_Sp=tB, template_park=qa, Sp_park=qb, stored_template_park=stored, rerun_template_park=mine_ctl,
                        total_Q2=tot, total_park=tot / PARK, total_hees=tot / HEES, relation=al, word=w)
    P(f"[{f}] G1: T_zz template {tA:+.4e}, S' {tB:+.4e} s^-2 ({al}); Q2 template {qa:.4f} x Park, S' {qb:.4f} x Park; "
      f"carrier total {tot:.4e} = {tot / PARK:.4f} x Park = {tot / HEES:.4f} x Hees -> G1 {w}")
# ---------------- G3
RES["G3"] = {}
for f in A0:
    a0 = A0[f]; ge = ge_of(GCAS, a0); k = [k for k in MYSUN["points"] if k.startswith(f"{f}|0.7|")][0]; pl = MYSUN["points"][k]["planets"]; rows = {}
    for nm, (rau, line) in PLAN.items():
        dg = float(sp_terms(np.array([MSUN]), np.array([rau * AU]), a0, ge, N, TS)[0]); tot = pl[nm] + abs(dg) / line
        rows[nm] = dict(template=pl[nm], Sp=abs(dg) / line, carrier_upper=tot)
    ppn = {}
    for nm, rau in (("Mercury", 0.387), ("1 AU", 1.0)):
        rg = np.geomspace(rau * AU, 10 * rau * AU, 2001); gs = G_SI * MSUN / rg ** 2; Kx = 2 * G_SI * MSUN / rg ** 3 + T_HOST
        gx = S(Kx) * (nu(np.sqrt(gs ** 2 + ge ** 2) / a0) - 1) * gs + np.abs(sp_terms(np.full(rg.size, MSUN), rg, a0, ge, N, TS))
        ppn[nm] = float(tr(gx, rg) / tr(gs, rg))
    ok = all(v["carrier_upper"] <= 1 for v in rows.values()) and all(v <= 2.3e-5 for v in ppn.values())
    RES["G3"][f] = dict(planets=rows, ppn_dphi_over_phi=ppn, word="PASSES" if ok else "FAILS")
    P(f"[{f}] G3: planets / line (template + |S'|): " + ", ".join(f"{k} {v['carrier_upper']:.3g} (S' {v['Sp']:.1e})" for k, v in rows.items())
      + f"; Newtonian-limit PPN |dPhi_x / dPhi_N| " + ", ".join(f"{k} {v:.2e}" for k, v in ppn.items()) + f" (lines 2.3e-5 gamma, 8e-5 beta) -> G3 {RES['G3'][f]['word']}")
# ---------------- G6: Pal 4 (Plummer, M 2 x 29,800 Msun generous, r_h 23 pc), extra-field reduction bound
PAL = {"canonical": dict(xe=0.092, D_aq=15.09, s_aq=2.131, D20=2.57, s20=1.329), "alt": dict(xe=0.084, D_aq=17.08, s_aq=2.222, D20=2.65, s20=1.338)}
RES["G6"] = {}
for f in A0:
    a0 = A0[f]; p = PAL[f]; M = 2 * 29800 * MSUN; a = 23 * PC / 1.305; ge = p["xe"] * a0
    r = np.geomspace(0.01 * a, 20 * a, 4001); gin = G_SI * M * r / (r ** 2 + a ** 2) ** 1.5
    Hrr = G_SI * M * (a ** 2 - 2 * r ** 2) / (r ** 2 + a ** 2) ** 2.5; Htt = G_SI * M / (r ** 2 + a ** 2) ** 1.5
    TH_ = np.sqrt(2 / 3 * (Hrr ** 2 + 2 * Htt ** 2)); K = TH_ + T_HOST
    mu = np.polynomial.legendre.leggauss(48); gm = np.sqrt(gin[:, None] ** 2 + ge ** 2 - 2 * gin[:, None] * ge * mu[0][None, :]); Wv = np.sum(mu[1] * WQ(gm, a0), 1) / 2
    Av = Sp(K) * Wv * (2 / 3) * Htt / TH_; Bv = Sp(K) * Wv * (2 / 3) * (Hrr - Htt) / TH_
    dsp = -0.5 * (np.gradient(Av, r) + np.gradient(Bv, r) + 2 * Bv / r)            # S' inward extra acceleration (local, l = 0)
    xtra = (nu(np.sqrt(gin ** 2 + ge ** 2) / a0) - 1) * gin
    delta = float(np.max(((1 - S(K)) * xtra + np.abs(dsp)) / xtra)); s_ch = (p["D_aq"] - p["D20"]) / (p["s_aq"] - p["s20"])
    dsig = p["s_aq"] * delta / 2; Dlo = p["D_aq"] - 3 * s_ch * dsig
    w = "FAILS" if Dlo >= 3.84 else "NOT EVALUABLE"
    RES["G6"][f] = dict(Kmax=float(K.max()), Smin=float(S(K).min()), delta=delta, s_chord=s_ch, dsigma=dsig, Delta_lower=Dlo, Delta_AQUAL=p["D_aq"], word=w,
                        pal4_word="NEWTON PREFERRED" if Dlo >= 3.84 else "NOT EVALUABLE")
    P(f"[{f}] G6 Pal 4: K max {K.max():.3e} s^-2, S min {S(K).min():.4f}, extra-field reduction bound {delta:.4f}; Delta >= {p['D_aq']:.2f} - 3 x {s_ch:.2f} x {dsig:.4f} = {Dlo:.2f} "
      f"(line +3.84) -> Pal 4 {RES['G6'][f]['pal4_word']} -> G6 {w}; P4R1 corner FRAGILE beside")
# ---------------- G16: disc rows, T <= 3e-29 generous
Tg = 3e-29; u = (Tg / TS) ** N; b16 = (1 - S(Tg)) + 3 * N * u / (1 + u)
RES["G16"] = dict(T=Tg, one_minus_S=1 - S(Tg), bound=b16, word="NOT DECIDED (by Carl's decision 12-07n)" if b16 <= 0.05 else "NOT GRADED FOR THIS COMPLETION")
P(f"G16: disc T <= {Tg:.0e}: 1 - S {1 - S(Tg):.2e}, field-change bound {b16:.4f} (line 0.05) -> {RES['G16']['word']}")
sfx = "_MUTATE" if FLIP else ""
json.dump(RES, open(os.path.join(HERE, f"rgt1_local{sfx}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"rgt1_local{sfx}.out"), "w").write("\n".join(out) + "\n")

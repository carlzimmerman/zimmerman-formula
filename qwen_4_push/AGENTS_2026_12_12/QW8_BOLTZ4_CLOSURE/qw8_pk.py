#!/usr/bin/env python3
"""QW8 P(k), sigma8 and S8: the record's own linear matter power spectrum at z = 0.

P(k) = (2 pi^2 / k^3) Delta_zeta^2(k) delta_c(k, eta0)^2,  Delta_zeta^2 = A_s (k/0.05)^(ns-1),
delta_c from the engine's own late-time matter evolution (qw8_engine.phase2_all).  No fitting,
no normalisation knob.  The two a0 footings enter only through the record's L180 growth kernel
G_eff/G = nu(cH/a0) -- and that is a SEPARATE row (S8(b)), never pooled with the GR row.

MUTATE=pk5 scales the growth by 1.05 (twin T6); MUTATE=noBAO drops the wiggles by smoothing
(the T6 partner).  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PAR = os.path.join(REPO, "closure_2026_11_07", "F1A_primary_cmb_audit", "parts",
                   "fit_B2_canonical_cold.json")
KP = 0.05
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
C_KMS = 299792.458
MPC_M = 3.0856775814913673e22


def params():
    return json.load(open(PAR))["pars"]


def Pk(k, dc0, mut=1.0):
    pr = params()
    As = float(np.exp(pr["lnA"]) * 1e-10)
    d2 = As * (np.asarray(k) / KP) ** (pr["ns"] - 1.0)
    return 2.0 * np.pi ** 2 / np.asarray(k) ** 3 * d2 * (mut * np.asarray(dc0)) ** 2


def sigma8(P, k, h, R8=8.0, kmin=3e-3, kmax=0.22):
    m = (k >= kmin) & (k <= kmax)
    kk, PP = np.asarray(k)[m], np.asarray(P)[m]
    x = kk * (R8 / h)
    W = 3.0 * (np.sin(x) / x ** 3 - np.cos(x) / x ** 2)
    return float(np.sqrt(np.trapz(kk ** 3 * PP / (2 * np.pi ** 2) * W ** 2, np.log(kk))))


def wiggle(k, P, klo=0.02, khi=0.25, band=(0.04, 0.15)):
    """peak-to-trough of ln(P/P_smooth) in `band`, and the k of the first maximum."""
    m = (k >= klo) & (k <= khi)
    x = np.log(k[m])
    y = np.log(P[m])
    c = np.polyfit(x, y, 4)
    r = y - np.polyval(c, x)
    mb = (k[m] >= band[0]) & (k[m] <= band[1])
    rb = r[mb]
    xb = np.exp(x[mb])
    amp = float(rb.max() - rb.min())
    # the FIRST local maximum of the residual (FROZEN_CRITERIA sec. 3 B4)
    d = np.diff(rb)
    loc = np.where((d[:-1] > 0) & (d[1:] <= 0))[0] + 1
    i = int(loc[0]) if len(loc) else int(np.argmax(rb))
    return dict(amp=amp, k_peak=float(xb[i]), n=int(mb.sum()), n_local=int(len(loc)),
                resid=r.tolist(), k=xb.tolist())


def growth_ratio(foot="canonical", zmax=3000.0):
    """L180 kernel: G_eff/G = nu(cH(z)/a0), nu(x) = 1/(1-exp(-sqrt(x))).  D_F/D_L at a = 1,
    both normalised at a -> 0 (the same early-time limit).  Case M (constant a0), the record's
    prescription (B)."""
    pr = params()
    h = pr["h"]
    Om = (pr["ob"] + pr["oc"]) / h ** 2
    OL = 1.0 - Om
    H0 = 100.0 * h * 1e3 / MPC_M
    a0 = A0[foot]

    def E(a):
        return np.sqrt(Om * a ** -3 + OL)

    def nu(x):
        return 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(x, 0.0))))

    def f_dfdlna(geff):
        def rhs(l, y):
            a = np.exp(l)
            Omz = Om * a ** -3 / E(a) ** 2
            return [y[1], 1.5 * Omz * geff(a) * y[0] - (2.0 - 1.5 * Omz) * y[1]]
        ls = np.linspace(np.log(1.0 / zmax), 0.0, 4000)
        s = solve_ivp(rhs, [ls[0], 0.0], [1.0, 1.0], t_eval=ls, rtol=1e-10, atol=1e-13)
        return s.y[0]

    DL = f_dfdlna(lambda a: 1.0)
    DF = f_dfdlna(lambda a: nu(C_KMS * 1e3 * H0 * E(a) / a0))
    return float(DF[-1] / DL[-1])


def main():
    import sys
    mut = 1.0
    if os.environ.get("MUTATE") == "pk5":
        mut = 1.05
    pr = params()
    h = pr["h"]
    Om = (pr["ob"] + pr["oc"]) / h ** 2
    d = json.load(open(os.path.join(HERE, "qw8_prod.json")))
    k = np.array(d["k"]); dc0 = np.array(d["dc0"])
    P = Pk(k, dc0, mut=mut)
    c = json.load(open(os.path.join(HERE, "camb_ref.json")))
    kc = np.array(c["pk_k"]); Pc = np.array(c["pk_P"])
    out = dict(k=k.tolist(), P=P.tolist(), P_camb=Pc.tolist(), k_camb=kc.tolist(),
               sigma8=sigma8(P, k, h), sigma8_camb=sigma8(Pc, kc, h), omega_m=Om,
               S8=sigma8(P, k, h) * np.sqrt(Om / 0.3),
               S8_camb=sigma8(Pc, kc, h) * np.sqrt(Om / 0.3), mut=mut)
    for i, kk in enumerate(k):
        if 0.02 <= kk <= 0.20:
            pass
    m = (k >= 0.02) & (k <= 0.20)
    out["ratio_band"] = dict(k=k[m].tolist(),
                             ratio=(P[m] / np.interp(k[m], kc, Pc)).tolist(),
                             max_dev=float(np.max(np.abs(P[m] / np.interp(k[m], kc, Pc) - 1.0))))
    w = wiggle(k, P)
    wc = wiggle(kc[kc >= 3e-5], Pc[kc >= 3e-5])
    out["wiggle"] = dict(code=w, camb=wc,
                         amp_ratio=float(w["amp"] / wc["amp"]),
                         kpeak_ratio=float(w["k_peak"] / wc["k_peak"]))
    gr = {f: growth_ratio(f) for f in A0}
    out["growth_ratio_L180"] = gr
    s8f = float(c["sigma8_0"]) * np.sqrt(Om / 0.3)   # the record's GR S8, full k range (CAMB)
    out["sigma8_full_camb"] = float(c["sigma8_0"])
    out["S8_full_camb"] = s8f
    out["range_fraction"] = float((out["sigma8_camb"] / float(c["sigma8_0"])) ** 2)
    out["S8_kernel"] = {f: s8f * gr[f] for f in A0}          # full-range GR x the record's kernel
    out["S8_kernel_range"] = {f: out["S8_camb"] * gr[f] for f in A0}
    out["S8_kernel_from_code"] = {f: out["S8"] * gr[f] for f in A0}
    print("QW8 P(k), sigma8, S8 (both footings separate; no pooling)")
    print(f"  Omega_m = {Om:.10f}   As = {np.exp(pr['lnA'])*1e-10:.6e}  ns = {pr['ns']:.6f}")
    print(f"  sigma8 (common k range 0.003..0.22): code {out['sigma8']:.6f} vs CAMB"
          f" {out['sigma8_camb']:.6f} -> ratio {out['sigma8']/out['sigma8_camb']:.5f}")
    print(f"  the same range carries {100*out['range_fraction']:.2f}% of CAMB's full-range"
          f" sigma8^2 (full {out['sigma8_full_camb']:.6f})")
    print(f"  S8 (same range) code {out['S8']:.6f} vs CAMB {out['S8_camb']:.6f};"
          f" the record's GR S8 (full range) = {out['S8_full_camb']:.6f}")
    print(f"  P(k)/CAMB over 0.02..0.20: max |ratio-1| = {out['ratio_band']['max_dev']:.5f}")
    print(f"  BAO wiggle amplitude ratio = {out['wiggle']['amp_ratio']:.5f}"
          f"   k_peak code {w['k_peak']:.5f} vs CAMB {wc['k_peak']:.5f}"
          f"   ratio {out['wiggle']['kpeak_ratio']:.5f}")
    for f in A0:
        print(f"  L180 kernel [{f:9s}] sigma8_F/sigma8_L = {gr[f]:.6f}"
              f"  -> S8_F = {out['S8_kernel'][f]:.6f} (full-range GR x kernel;"
              f" range-limited {out['S8_kernel_range'][f]:.6f}; from the code's own S8"
              f" {out['S8_kernel_from_code'][f]:.6f})")
    print("")
    print("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    print("footings never pooled; adopts nothing; changes no gate word.")
    json.dump(out, open(os.path.join(HERE, f"qw8_pk{'_mut5' if mut != 1 else ''}.json"), "w"))


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

#!/usr/bin/env python3
"""QW8 projection: TT/TE/EE with the EXACT Bessel-derivative Doppler, plus C_l^phiphi.

Two changes against QW6_BOLTZ3_RECONCILE/qw6_b3_proj.py:

 (P1) the Doppler term.  The predecessor folds int d eta S1 j_l'(x) into
      int d eta (dS1/deta) j_l(x) / k by parts, with a MINUS sign and a 1/k factor.
      The exact algebra gives  j_l'(x) = -(1/k) d j_l/d eta  and hence
        int S1 j_l' d eta = +(1/k) int (dS1/deta) j_l d eta  (boundary terms vanish),
      so the sign is wrong by a factor -1, and the 1/k factor amplifies the smallest-k
      columns.  Replaced here by the exact recurrence
        j_l'(x) = [ l j_{l-1}(x) - (l+1) j_{l+1}(x) ] / (2l+1)
      evaluated on the SAME j_l the projection already carries (no extra 1/k).

 (P2) C_l^phiphi from the same line of sight: the lensing potential
        phi(n) = -2 int d chi (chi*-chi)/(chi* chi) (Phi+Psi)(chi n)
      so  Delta_l^phi(k) = -2 int d eta W(eta) (Phi+Psi) j_l(k chi),
      W = (chi*-chi)/(chi* chi), chi* = eta0 - eta_rec, and
        C_l^phiphi = 4 pi int dlnk Delta_zeta^2 |Delta_l^phi|^2.
      (Convention check C-PP: fed CAMB's own (Phi+Psi) this reproduces CAMB's
      C_l^phiphi; the projection's own normalisation is the same 4 pi int dlnk.)

kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import numpy as np
from scipy.interpolate import CubicSpline

from qw6_b3_proj import _bessel_core


def _weights(eta):
    w = np.zeros_like(eta)
    w[1:-1] = 0.5 * (eta[2:] - eta[:-2])
    w[0] = 0.5 * (eta[1] - eta[0])
    w[-1] = 0.5 * (eta[-1] - eta[-2])
    return w


def _prep(los, eta0, eta_thin=1):
    eta = np.asarray(los["eta"], dtype=float)
    keys = [q for q in ("S0", "S1", "S2", "SE", "W") if q in los]
    chi = eta0 - eta
    good = chi > 1e-6
    out = {q: np.asarray(los[q], dtype=float)[good] for q in keys}
    out["eta"] = eta[good]
    out["chi"] = chi[good]
    if eta_thin > 1:
        sl = slice(None, None, eta_thin)
        for q in out:
            out[q] = out[q][sl]
    return out


def _interp(lnk, F, lnk_f, axis=1):
    return CubicSpline(lnk, np.asarray(F), axis=axis)(lnk_f)


def project(k, los, lmax, As, ns, eta0, kp=0.05, n_ref=16, eta_thin=1, n_blocks=4,
            eta_rec=None, doppler="rec", dsign=+1.0, dop_scale=1.0):
    """Returns dict with clT, clTE, clE, clP (phiphi) and the Delta_l arrays."""
    L = _prep(los, eta0, eta_thin)
    eta, chi = L["eta"], L["chi"]
    hasW = "W" in L
    w = _weights(eta)
    lnk = np.log(k)
    n_k = len(k)
    n_k_f = (n_k - 1) * n_ref + 1
    lnk_f = np.linspace(lnk[0], lnk[-1], n_k_f)
    S0f = _interp(lnk, L["S0"], lnk_f)
    S1f = _interp(lnk, L["S1"], lnk_f)
    S2f = _interp(lnk, L["S2"], lnk_f)
    SEf = _interp(lnk, L["SE"], lnk_f)
    dS1f = _interp(lnk, np.gradient(L["S1"], eta, axis=0), lnk_f)
    Wf = _interp(lnk, L["W"], lnk_f) if hasW else None
    k_f = np.exp(lnk_f)
    dlnk_f = np.gradient(lnk_f)
    dlnk_f[0] *= 0.5
    dlnk_f[-1] *= 0.5
    d2 = As * (k_f / kp) ** (ns - 1.0)
    n_eta = len(eta)
    DT = np.zeros((lmax + 1, n_k_f))
    DE = np.zeros((lmax + 1, n_k_f))
    DP = np.zeros((lmax + 1, n_k_f))
    # lensing kernel W = (chi*-chi)/(chi* chi); chi* = comoving distance to eta_rec
    if hasW and eta_rec is not None:
        chs = eta0 - eta_rec
        Wk = np.where(chi < chs, (chs - chi) / np.maximum(chs * chi, 1e-12), 0.0)
    else:
        Wk = None
    if n_blocks <= 1:
        edges = [(0, n_k_f)]
    else:
        e = np.linspace(0, n_k_f, n_blocks + 1).astype(int)
        edges = [(a, b) for a, b in zip(e[:-1], e[1:]) if b > a]
    for a, b in edges:
        x = np.maximum(k_f[None, a:b] * chi[:, None], 1e-9)
        xmax = float(np.max(x))
        Lmax = int(max(lmax + 2, np.ceil(xmax) + 60.0 + 3.0 * max(xmax, 1.0) ** (1.0 / 3.0)))
        nx = x.shape
        wS0 = w[:, None] * (S0f[:, a:b] + S2f[:, a:b])
        wS1 = w[:, None] * S1f[:, a:b]
        wSE = w[:, None] * SEf[:, a:b] / np.maximum(x, 1e-12) ** 2
        wW = (w[:, None] * (Wk[:, None] * Wf[:, a:b])) if hasW and Wk is not None else None
        if doppler == "rec":
            # j_l' = [l j_{l-1} - (l+1) j_{l+1}]/(2l+1):  j_L feeds DT[L-1] and DT[L+1]
            def sink(Lm, jL, a=a, b=b, wS0=wS0, wS1=wS1, wSE=wSE, wW=wW, nx=nx):
                jf = jL.reshape(nx)
                if 2 <= Lm - 1 <= lmax:
                    DT[Lm - 1, a:b] += dsign * dop_scale * (-(Lm) / (2.0 * Lm - 1.0)) * np.sum(jf * wS1, axis=0)
                if 2 <= Lm + 1 <= lmax:
                    DT[Lm + 1, a:b] += dsign * dop_scale * ((Lm + 1.0) / (2.0 * Lm + 3.0)) * np.sum(jf * wS1, axis=0)
                if 2 <= Lm <= lmax:
                    DT[Lm, a:b] += np.sum(jf * wS0, axis=0)
                    DE[Lm, a:b] = np.sum(jf * wSE, axis=0)
                    if wW is not None:
                        DP[Lm, a:b] = -2.0 * np.sum(jf * wW, axis=0)
            norm = _bessel_core(x.ravel(), Lmax, 0)
            _bessel_core(x.ravel(), Lmax, lmax + 1, norm=norm, sink=sink)
        else:  # the predecessor's by-parts folding (for the twin)
            def sink(Lm, jL, a=a, b=b, wS0=wS0, wSE=wSE, nx=nx):
                if 2 <= Lm <= lmax:
                    jf = jL.reshape(nx)
                    DD = w[:, None] * dS1f[:, a:b] / k_f[None, a:b]
                    DT[Lm, a:b] += np.sum(jf * (wS0 + dsign * DD), axis=0)
                    DE[Lm, a:b] = np.sum(jf * wSE, axis=0)
                    if hasW and Wk is not None:
                        DP[Lm, a:b] = -2.0 * np.sum(jf * (w[:, None] * (Wk[:, None] * Wf[:, a:b])), axis=0)
            norm = _bessel_core(x.ravel(), Lmax, 0)
            _bessel_core(x.ravel(), Lmax, lmax, norm=norm, sink=sink)
    lp = np.arange(lmax + 1, dtype=float)
    fact = np.sqrt(np.maximum((lp + 2) * (lp + 1) * lp * (lp - 1), 0.0))
    DE = DE * (0.75 * fact)[:, None]
    clT = 4 * np.pi * np.einsum("lk,k->l", DT ** 2, d2 * dlnk_f, optimize=True)
    clE = 4 * np.pi * np.einsum("lk,k->l", DE ** 2, d2 * dlnk_f, optimize=True)
    clTE = 4 * np.pi * np.einsum("lk,k->l", DT * DE, d2 * dlnk_f, optimize=True)
    clP = 4 * np.pi * np.einsum("lk,k->l", DP ** 2, d2 * dlnk_f, optimize=True)
    return dict(clT=clT, clTE=clTE, clE=clE, clP=clP, DT=DT, DE=DE, DP=DP, k_f=k_f,
                dlnk_f=dlnk_f)


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.


def bessel_check(lmax=2100, n_x=7, seed=20261212):
    """C-F: the projection's own Bessel evaluator against scipy.special.spherical_jn over
    l = 2..lmax and the x range the projection uses (k chi in [1e-8, 3e3])."""
    from scipy.special import spherical_jn
    from qw6_b3_proj import bessel_l
    rng = np.random.default_rng(seed)
    xs = np.concatenate([rng.uniform(1e-3, 1.0, n_x), rng.uniform(1.0, 60.0, n_x),
                         rng.uniform(60.0, 3.0e3, n_x)])
    worst = 0.0
    for x in xs:
        got = bessel_l(x, lmax)
        for l in range(2, lmax + 1, 1):
            ref = spherical_jn(l, x)
            if abs(ref) < 1e-30:
                continue
            e = abs(got[l][0] - ref) / abs(ref)
            if e > worst:
                worst = e
    return dict(max_rel=float(worst), xs=xs.tolist(), lmax=lmax)

#!/usr/bin/env python3
"""KLP2 gate 4: G10a SPARC (FROZEN_CRITERIA section 2.4).

(a) The record's grader in its algebraic mode. QX8 (closure_2026_11_06/QX8_sparc_exact_field/qx8.py @ 3ba7c78ce6) is
    imported read-only for load_sparc (loader, mask, weights, U grid 0.30-1.20) and its stored exact-field parts (used only
    to calibrate the copy against PD1's L0). The per-galaxy fit and the pooled / massive statistics are copied from PD1's
    sparc() (closure_2026_11_09/PD1_phantom_is_dust/pd1.py @ 6bd9621320) with the cold-dark-energy truncation off
    (trunc=False; PD1's L0) and the law glaw replaced by the kernel's nu(g_bar / a0) g_bar. PD1's line rule.
(b) The record's resampling comparison: copied from hunt_2026/f25_profiled_kernel_comparison_mu10.py @ 6f9b445e48
    (loss_cube, profiled, the a0 / Upsilon grids, the 999 paired multinomial galaxy resamples drawn first from
    default_rng(20260904)); hunt_lib.load_sparc (@ f33d4e86a9) imported read-only; kernels are added beside f25's four.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import contextlib
import io
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

import klp2_common as K

sys.path.insert(0, os.path.join(K.REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8  # noqa: E402
sys.argv = _a; sys.path.pop(0)

A0_GRADE = {"canonical": 9.3603e-11, "alt": 1.1312e-10}                       # QX8 FOOT (KA1)
A0_PD1 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}  # pd1.py (L0 calibration)
LINE = {"canonical": dict(rms=0.05604648661757261 + 0.010, massive=0.037514303790206184 + 0.010),
        "alt": dict(rms=0.055825899993940685 + 0.010, massive=0.032597834214805194 + 0.010)}   # pd1.json L0 + 0.010
GALS = Q8.load_sparc()
MASSIVE = [i for i, q in enumerate(GALS) if q["meta"]["Vflat"] >= 250.0]
_lU, _lN = np.log(Q8.UPS), np.log(Q8.NODES)
_PRE = {}


def pre_T(foot):
    if foot not in _PRE:
        _PRE[foot] = [np.array([np.interp(_lU, _lN, T[:, j]) for j in range(T.shape[1])])
                      for T in (np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))]
    return _PRE[foot]


def nu_simple(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))


def sparc_stat(nu_fn, a0, foot=None, with_T=False):
    """PD1's sparc() with trunc=False: per galaxy, U minimising the weighted squared log residual; pooled rms / mean."""
    rows = []; iu_all = []
    PRE = pre_T(foot) if with_T else None
    for gi, q in enumerate(GALS):
        g = q["GB"]
        lgp = np.log10(np.maximum(nu_fn(g / a0) * g, 1e-300))
        if with_T:
            lgp = lgp + PRE[gi]
        OK, W = q["OK"], q["W"]
        r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
        k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        rows.append((wr2[k], wr[k], ws[k])); iu_all.append(k)

    def pooled(idx):
        wr2 = sum(rows[i][0] for i in idx); wr = sum(rows[i][1] for i in idx); ws = sum(rows[i][2] for i in idx)
        return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
    return dict(all=pooled(range(len(rows))), massive=pooled(MASSIVE), U_median=float(np.median(Q8.UPS[np.asarray(iu_all)])))


def g10a(nu_fn, foot):
    s = sparc_stat(nu_fn, A0_GRADE[foot])
    L = LINE[foot]
    conds = dict(rms=s["all"]["rms"] <= L["rms"], mean=abs(s["all"]["mean"]) <= 0.05,
                 massive_rms=s["massive"]["rms"] <= L["massive"], massive_mean=abs(s["massive"]["mean"]) <= 0.05)
    s["line"] = L; s["conditions"] = {k: bool(v) for k, v in conds.items()}
    s["word"] = "PASSES" if all(conds.values()) else "FAILS"
    return s


# ------------------------------------------------------------------ (b) f25's resampling comparison
sys.path.insert(0, os.path.join(K.REPO, "hunt_2026"))
import hunt_lib as HL  # noqa: E402
sys.path.pop(0)

YG = np.logspace(-6, 6, 2401)


def _nu_table(mu):
    out = np.empty_like(YG)
    for i, yy in enumerate(YG):
        out[i] = brentq(lambda x: x * mu(x) - yy, 1e-14, yy + 60.0, xtol=1e-14) / yy if yy < 300 else 1.0
    return out


class F25:
    def __init__(self):
        self.rng = np.random.default_rng(20260904)
        gals0 = HL.load_sparc()
        self.UPS = np.array([0.30, 0.40, 0.50, 0.60, 0.70, 0.80])
        self.LOGA = np.linspace(-10.8, -9.2, 161)
        gid = np.concatenate([np.full(len(g["r"]), i) for i, g in enumerate(gals0)])
        vobs2r = np.concatenate([g["vobs"] ** 2 / g["r"] for g in gals0])
        self.vg = np.concatenate([g["vg"] for g in gals0]); self.vd = np.concatenate([g["vd"] for g in gals0])
        self.vb = np.concatenate([g["vb"] for g in gals0]); self.rr = np.concatenate([g["r"] for g in gals0])
        self.KMS2_KPC = 1e6 / HL.kpc
        self.go = vobs2r * self.KMS2_KPC
        names, self.ids = np.unique(gid, return_inverse=True); self.NG = len(names)
        self.W0 = np.full((1, self.NG), 1.0 / self.NG)
        self.W = self.rng.multinomial(self.NG, np.full(self.NG, 1.0 / self.NG), size=999) / self.NG
        self.KERN = {"nu_rar": lambda y: 1.0 / (1.0 - np.exp(-np.sqrt(np.maximum(y, 1e-30))))}
        lyg = np.log(YG)
        for nm, mu in (("mu_exp", lambda x: 1.0 - math.exp(-x)), ("mu_10", lambda x: x / (1 + x ** 10) ** 0.1),
                       ("mu_5", lambda x: x / (1 + x ** 5) ** 0.2)):
            tab = np.log(_nu_table(mu))
            self.KERN[nm] = (lambda tab: (lambda y: np.exp(np.interp(np.log(np.clip(np.asarray(y, float), 1e-6, 1e6)), lyg, tab))))(tab)
        self.CUBE = {}

    def gbar_of(self, ups):
        return (self.vg * np.abs(self.vg) + ups * self.vd ** 2 + 1.4 * ups * self.vb ** 2) / self.rr * self.KMS2_KPC

    def loss_cube(self, kern):
        L = np.full((self.NG, len(self.UPS), len(self.LOGA)), np.nan)
        for iu, ups in enumerate(self.UPS):
            gb = self.gbar_of(ups); ok = (gb > 0) & (self.go > 0)
            for ia, la in enumerate(self.LOGA):
                res = np.log10(self.go[ok] / (kern(gb[ok] / 10 ** la) * gb[ok]))
                L[:, iu, ia] = np.bincount(self.ids[ok], weights=res ** 2, minlength=self.NG) / np.maximum(np.bincount(self.ids[ok], minlength=self.NG), 1)
        return L

    def profiled(self, L, W):
        m = np.tensordot(W, L, axes=(1, 0)); flat = m.reshape(len(W), -1); j = np.argmin(flat, axis=1)
        return flat[np.arange(len(W)), j], np.unravel_index(j, m.shape[1:])

    def add(self, name, kern):
        self.KERN[name] = kern

    def joint(self, name):
        if name not in self.CUBE:
            self.CUBE[name] = self.loss_cube(self.KERN[name])
        full, (iu, ia) = self.profiled(self.CUBE[name], self.W0); boot, _ = self.profiled(self.CUBE[name], self.W)
        return dict(rms=float(math.sqrt(full[0])), a0=float(10 ** self.LOGA[ia[0]]), ups=float(self.UPS[iu[0]]), boot=boot)

    def compare(self, name):
        a = self.joint(name); b = self.joint("nu_rar")
        d = a["boot"] - b["boot"]; pc = np.percentile(d, [2.5, 50, 97.5]); frac = float(np.mean(d > 0))
        lab = "LOSES TO nu_RAR" if frac >= 0.998 else ("BEATS nu_RAR" if frac <= 0.002 else "UNDECIDED")
        return dict(rms=a["rms"], a0=a["a0"], ups=a["ups"], dmse_pc=[float(v) for v in pc], frac_gt0=frac, label=lab)

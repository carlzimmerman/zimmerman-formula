#!/usr/bin/env python3
"""FSA1 clock: from the 4000 A break to a mean forming time, by outside star spectra (E-MILES) and one-parameter histories;
and from gas share to a forming time by a fixed gas-using time. No speed is read here.
Information only; adopts nothing; kappa = 1/2 FITTED."""
import os, sys, numpy as np; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data")
OM, H0 = 0.315, 67.4; TH = 977.8 / H0                                  # Gyr
E = lambda z: np.sqrt(OM * (1 + z) ** 3 + 1 - OM)
zg = np.linspace(0, 30, 30001); _y = 1 / ((1 + zg) * E(zg)); LB = TH * np.concatenate([[0], np.cumsum(0.5 * (_y[1:] + _y[:-1]) * np.diff(zg))]); T0 = TH * 2 / 3 / np.sqrt(1 - OM) * np.arcsinh(np.sqrt((1 - OM) / OM))
Eb = lambda t: E(np.interp(t, LB, zg))                                 # H/H0 at lookback t (Gyr)
START = T0 - 1.0                                                       # stars begin 1 Gyr after the start
tt = np.linspace(0, START, 2561); dt = tt[1] - tt[0]
RATE = np.linspace(-1.2, 3.0, 211)                                     # 1/tau in 1/Gyr; > 0 falling with time, < 0 rising
def hist(k): s = np.exp(k * (tt - (START if k > 0 else 0))); return s / s.sum()
def dn_ssp(m):
    """light per wave number of each single-age population at metal index m: 4000 to 4100 and 3850 to 3950"""
    Z = np.load(os.path.join(EXT, "lam2_templates_2026_11_03", "spectra_emiles_9.0.npz")); l = Z["lam"]; f = Z["templates"][:, :, m] * l[:, None] ** 2; b = lambda a, c: f[(l >= a) & (l <= c)].mean(0); return Z["ages"], b(4000, 4100), b(3850, 3950)
CACHE = {}
def clock(m=4):
    """for each history: Dn4000, mean lookback time, H/H0 at that time, mean of H/H0, new stars per star per Gyr"""
    if m in CACHE: return CACHE[m]
    ag, r, b = dn_ssp(m); q = np.log10(np.maximum(tt, 0.0631)); R = np.exp(np.interp(q, np.log10(ag), np.log(r))); B = np.exp(np.interp(q, np.log10(ag), np.log(b))); o = []
    for k in RATE: s = hist(k); t = (s * tt).sum(); o.append(((s * R).sum() / (s * B).sum(), t, Eb(t), (s * Eb(tt)).sum(), s[0] / dt))
    CACHE[m] = np.array(o).T; return CACHE[m]
def log_e(dn, m=4, mean=False, shift=0.0):
    """log H/H0 at settling from the measured break; outside the range of the histories the end value is taken"""
    c = clock(m); i = np.argsort(c[0]); return np.interp(np.asarray(dn) + shift, c[0][i], np.log10(c[3 if mean else 2])[i])
def log_e_gas(lgs, tdep=4.5, mean=False):
    """the same from log(1.33 HI/stars): stars formed now = HI / tdep; the share given back is taken off both sides"""
    c = clock(); now = 10 ** np.asarray(lgs) / 1.33 / tdep; j = np.argsort(c[4]); return np.interp(now, c[4][j], np.log10(c[3 if mean else 2])[j])
if __name__ == "__main__":
    print(f"age of the universe {T0:.2f} Gyr"); c = clock()
    for i in range(0, 211, 14): print(f"1/tau {RATE[i]:+.2f}  Dn4000 {c[0][i]:.3f}  mean age {c[1][i]:5.2f} Gyr  H/H0 then {c[2][i]:.2f}  mean H/H0 {c[3][i]:.2f}  new stars per star per Gyr {c[4][i]:.4f}")
    for m in (2, 3, 4, 5): print("metals", m, "log E at Dn 1.1..1.8", np.round(log_e(np.arange(1.1, 1.85, 0.1), m), 3), " mean", np.round(log_e(np.arange(1.1, 1.85, 0.1), m, True), 3))
    print("from gas share, log E at log gas/stars -1.5..1:", np.round(log_e_gas(np.arange(-1.5, 1.1, 0.5)), 3))

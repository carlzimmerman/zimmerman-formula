#!/usr/bin/env python3
"""RPC1 analysis: primary and secondary statistics, labels, variants and y bins,
for a catalogue already reduced to the frozen cuts (FROZEN_CRITERIA sections 2-4)."""
import numpy as np
import rpc1_common as C

_MODEL = {}


def model():
    if not _MODEL:
        th = C.model_population(seed=3, n=3_000_000, ecc='thermal')
        fl = C.model_population(seed=4, n=3_000_000, ecc='flat')
        _MODEL['vth'], _MODEL['vfl'] = C.model_vt(th), C.model_vt(fl)
        _MODEL['med_w'], _MODEL['R_w'] = C.mixture_tables(_MODEL['vth'], _MODEL['vfl'])
    return _MODEL


def score(vt, fixed_frac, twin_ok=True, boot=True):
    M = model()
    gt, st, n, _ = C.gamma_hat(vt, M['vth'], nboot=400 if boot else 50)
    gf, sf, _, _ = C.gamma_hat(vt, M['vfl'], nboot=400 if boot else 50)
    lp = C.label_primary(gt, st, gf, sf, n, fixed_frac, twin_ok)
    m = C.gamma_mix_boot(vt, M['med_w'], M['R_w'], nboot=300 if boot else 50)
    ls = C.label(m['gamma'], m['sigma'], n, fixed_frac, twin_ok)
    shape_out = (m['R'] < M['R_w'].min() - 2 * m['sigma_R']) or (m['R'] > M['R_w'].max() + 2 * m['sigma_R'])
    return dict(n=int(n), fixed_frac=float(fixed_frac), gamma_th=gt, sigma_th=st, gamma_fl=gf, sigma_fl=sf,
                primary=lp, gamma_mix=m['gamma'], sigma_mix=m['sigma'], w=m['w'], sigma_w=m['sigma_w'],
                R=m['R'], sigma_R=m['sigma_R'], secondary=ls, shape_outside_bracket=bool(shape_out),
                median_vt=float(np.median(C.capped(vt))))


def fmt(tag, r):
    s = (f"{tag:34s} N={r['n']:6d} fixed={r['fixed_frac']:.3f} | th {r['gamma_th']:.4f}+-{r['sigma_th']:.4f} "
         f"fl {r['gamma_fl']:.4f}+-{r['sigma_fl']:.4f} -> {r['primary']:13s} | mix {r['gamma_mix']:.4f}+-"
         f"{r['sigma_mix']:.4f} w={r['w']:.2f} R={r['R']:.3f} -> {r['secondary']}")
    if r['shape_outside_bracket']:
        s += ' [SHAPE OUTSIDE BRACKET]'
    return s


def ybins(vt, Mt, s_au):
    M = model(); out = {}
    for name, a0 in (('canonical', C.A0_CAN), ('alt', C.A0_ALT)):
        ly = np.log10(C.G * Mt * C.MSUN / (s_au * C.AU) ** 2 / a0)
        rows = []
        for lo, hi in zip(C.LOGY_BINS[:-1], C.LOGY_BINS[1:]):
            m = (ly >= lo) & (ly < hi)
            if m.sum() < 50:
                rows.append(dict(lo=float(lo), hi=float(hi), n=int(m.sum()))); continue
            gt, st, n, _ = C.gamma_hat(vt[m], M['vth'], nboot=200)
            gf, sf, _, _ = C.gamma_hat(vt[m], M['vfl'], nboot=200)
            rows.append(dict(lo=float(lo), hi=float(hi), n=int(n), gamma_th=gt, sigma_th=st, gamma_fl=gf, sigma_fl=sf))
        out[name] = rows
    return out


def print_ybins(yb):
    for name, rows in yb.items():
        print(f"  y bins ({name}, information only):")
        for r in rows:
            if 'gamma_th' in r:
                print(f"    log10 y {r['lo']:.1f}-{r['hi']:.1f}: N={r['n']:5d} th {r['gamma_th']:.4f}+-{r['sigma_th']:.4f} "
                      f"fl {r['gamma_fl']:.4f}+-{r['sigma_fl']:.4f}")
            else:
                print(f"    log10 y {r['lo']:.1f}-{r['hi']:.1f}: N={r['n']:5d} (fewer than 50, not computed)")

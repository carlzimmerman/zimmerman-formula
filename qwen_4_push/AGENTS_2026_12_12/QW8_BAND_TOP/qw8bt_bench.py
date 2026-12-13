#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
qw8bt_bench.py -- QW8_BAND_TOP
==============================
BUILD THE MISSING UPPER ENDPOINT OF ARM A'S G2 BAND IN THE RECORD'S OWN KERNEL K-AQUAL.

The object: a two-body composition benchmark whose subtraction is DERIVED, not fitted --
the monopole self-term of each star is removed pointwise and replaced by its exact analytic
(self)force (zero), while the other star's isolated cloud is replaced by its exact shell-theorem
force.  The remaining residual has no point singularity and is integrated on a grid centred on
the star being asked about, so the self-cloud quadrature vanishes by symmetry (odd integrand,
symmetric z-grid).  Full derivation in FROZEN_CRITERIA.md section 3.

The benchmark must pass its own q -> 0 control (the record's PART C2b bars: 1 % at y = 1,
5 % at y = 10) and a resolution-doubling check BEFORE any band number is quoted.  It is also
required to reproduce the record's own printed Route A f_tm rows (1.595, 1.679, 1.739, 1.694,
1.409 at 480x960) and the kernel-independent deep-MOND total-mass factors as y -> 0.

If the benchmark passes, the record's Amendment-10 harness (imported unchanged from
QW8_BAND_KAQUAL/qw8bk_band.py, only part_c2 replaced) computes the K-AQUAL band TOP, and the
K-AQUAL asymptote 1.177377 / 1.212800 is graded per footing.

Usage
  qw8bt_bench.py derive                 full run -> qw8bt.out + QW8_BAND_TOP_results.json
  qw8bt_bench.py control                rerun the q->0 control + one resolution probe (must exit 0)
  qw8bt_bench.py twin T1|T2|T3|T4|T5|T6 each must FAIL on content (exit 1)

Exit 0 in derive iff every gating check passes and the word is TOP-COMPUTED.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys

sys.dont_write_bytecode = True

import hashlib
import json
import math
import pathlib
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]                    # lane is three levels below the repo root
HARNESS_DIR = REPO / "qwen_4_push" / "AGENTS_2026_12_12" / "QW8_BAND_KAQUAL"
HARNESS_PATH = HARNESS_DIR / "qw8bk_band.py"
HARNESS_REL = "qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/qw8bk_band.py"
HARNESS_SHA = "a5d182ebe0ff9663dda2def682aee549ed804d3cc1612067f51cc50aa072f978"

sys.path.insert(0, str(HARNESS_DIR))
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
import qw8bk_band as H                    # noqa: E402  (import-safe; main() is __main__-guarded)
import wide_binary_pipeline as wbp        # noqa: E402

T_START = time.time()


class Out:
    """capture everything printed (ours and the imported harness's) into one .out file."""

    def __init__(self):
        self.buf = []
        self.stdout = sys.stdout

    def write(self, s):
        self.stdout.write(s)
        self.buf.append(s)

    def flush(self):
        self.stdout.flush()

    def text(self):
        return "".join(self.buf)


OUT = Out()

FAIL = []
NCHK = [0]


def P(s=""):
    print(s, flush=True)


def check(cond, label, detail=""):
    """A gating check.  A failed check is recorded, and the word it guards moves per the
    frozen failure rules (FROZEN_CRITERIA section 8)."""
    NCHK[0] += 1
    ok = bool(cond)
    if ok:
        P(f"  [ok] {label}" + (f"   {detail}" if detail else ""))
    else:
        P(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
        FAIL.append(label)
    return ok


def info(label, detail=""):
    P(f"  [info] {label}" + (f"   {detail}" if detail else ""))


# =================================================================================================
# BENCHMARK -- derived monopole subtraction (FROZEN_CRITERIA section 3)
# =================================================================================================
INNER = 1.0e-5
RMAX_FAC = 3.0e3
NRHO_HI, NZ_HI = 480, 960          # production
NRHO_LO, NZ_LO = 960, 1920         # resolution-doubling partner
Y_BENCH = H.Y_BENCH
Q_BENCH = (0.3, 0.5, 0.7, 1.0)
RECORD_ROUTE_A_MEDIANS = np.array([1.595, 1.679, 1.739, 1.694, 1.409])

_CACHE = {}


def _grid(y_tot, z_i, nrho, nz, inner, rmax_fac):
    """cylindrical grid with z symmetric about the star at z_i (the symmetry that makes the
    self-cloud quadrature vanish exactly)."""
    r0 = math.sqrt(1.0 / y_tot)
    rmax = rmax_fac * max(r0, 1.0)
    rho = np.logspace(math.log10(inner * r0), math.log10(rmax), nrho)
    zp = np.logspace(math.log10(inner * r0), math.log10(rmax), nz // 2)
    zloc = np.concatenate([-zp[::-1], zp]) + z_i
    RHO, Z = np.meshgrid(rho, zloc, indexing="ij")
    return r0, rho, zloc, RHO, Z


def _S_full(K, M1, M2, z1, z2, RHO, Z):
    """the record's PART C2 phantom source S = -dnu/dy * (grad|gN| . gN), pointwise."""
    d1r, d1z = RHO, Z - z1
    d2r, d2z = RHO, Z - z2
    s1 = np.sqrt(d1r ** 2 + d1z ** 2)
    s2 = np.sqrt(d2r ** 2 + d2z ** 2)
    gr = -(M1 * d1r / s1 ** 3 + M2 * d2r / s2 ** 3)
    gz = -(M1 * d1z / s1 ** 3 + M2 * d2z / s2 ** 3)
    gm = np.hypot(gr, gz)
    Jrr = -(M1 * (1 / s1 ** 3 - 3 * d1r ** 2 / s1 ** 5)
            + M2 * (1 / s2 ** 3 - 3 * d2r ** 2 / s2 ** 5))
    Jzz = -(M1 * (1 / s1 ** 3 - 3 * d1z ** 2 / s1 ** 5)
            + M2 * (1 / s2 ** 3 - 3 * d2z ** 2 / s2 ** 5))
    Jrz = -(M1 * (-3 * d1r * d1z / s1 ** 5) + M2 * (-3 * d2r * d2z / s2 ** 5))
    dgm_r = (gr * Jrr + gz * Jrz) / np.maximum(gm, 1e-300)
    dgm_z = (gr * Jrz + gz * Jzz) / np.maximum(gm, 1e-300)
    S = -K.dnu_dy(gm) * (dgm_r * gr + dgm_z * gz)
    return S, s1, s2


def _S_single(K, M, s):
    """S of an isolated star of mass M at distance s: -dnu/dy(M/s^2) * (2 M^2 / s^5).
    This is the same record formula applied to the isolated field g = -M xhat / s^2."""
    return -K.dnu_dy(M / s ** 2) * (2.0 * M ** 2 / s ** 5)


def _quad(S, rho, zloc, zstar, RHO, Z):
    """the record's PART C2 quadrature (1/4pi * 2pi = 1/2 factor included)."""
    dz = zstar - Z
    ker = dz * RHO / np.maximum(RHO ** 2 + dz ** 2, 1e-300) ** 1.5
    return -0.5 * np.trapz(np.trapz(S * ker, rho, axis=0), zloc)


def eps_ex_subtracted(K, y_tot, q, nrho=NRHO_HI, nz=NZ_HI, inner=INNER, rmax_fac=RMAX_FAC):
    """exact QUMOND two-body relative-force excess with the derived monopole subtraction."""
    key = (K.name, float(y_tot), float(q), int(nrho), int(nz), float(inner), float(rmax_fac))
    if key in _CACHE:
        return _CACHE[key]
    Mt = 1.0
    M1, M2 = Mt / (1 + q), q * Mt / (1 + q)
    r0 = math.sqrt(Mt / y_tot)
    z1, z2 = -r0 / 2, r0 / 2
    masses = {1: M1, 2: M2}
    zs = {1: z1, 2: z2}
    a_ph = {}
    for i, j in ((1, 2), (2, 1)):
        _, rho, zloc, RHO, Z = _grid(y_tot, zs[i], nrho, nz, inner, rmax_fac)
        S, s1, s2 = _S_full(K, M1, M2, z1, z2, RHO, Z)
        si = s1 if i == 1 else s2
        sj = s2 if i == 1 else s1
        Sres = S - _S_single(K, masses[i], si) - _S_single(K, masses[j], sj)
        F_other = (float(K.nu(masses[j] / r0 ** 2)) - 1.0) * masses[j] / r0 ** 2
        sign = +1.0 if j == 2 else -1.0        # the other star lies at +z for i=1, -z for i=2
        a_ph[i] = sign * F_other + _quad(Sres, rho, zloc, zs[i], RHO, Z)
    a_rel = Mt / r0 ** 2 + (a_ph[1] - a_ph[2])
    eps = a_rel / (Mt / r0 ** 2) - 1.0
    _CACHE[key] = eps
    return eps


def f_tm_of(K, y_tot, q, **kw):
    return (float(K.nu(y_tot)) - 1.0) / eps_ex_subtracted(K, y_tot, q, **kw)


def rows_at(K, nrho, nz, inner=INNER, rmax_fac=RMAX_FAC):
    rows, meds = [], []
    for yv in Y_BENCH:
        row = [f_tm_of(K, yv, q, nrho=nrho, nz=nz, inner=inner, rmax_fac=rmax_fac)
               for q in Q_BENCH]
        rows.append(row)
        meds.append(float(np.median(row)))
    return np.array(meds), rows


def self_quadrature(K, nrho=NRHO_HI, nz=NZ_HI):
    """the discretized force of an isolated unit cloud at its own centre on its centred grid.
    The integrand is odd in z about the star and the z-grid is symmetric -> exact zero."""
    _, rho, zloc, RHO, Z = _grid(10.0, 0.0, nrho, nz, INNER, RMAX_FAC)
    s = np.sqrt(RHO ** 2 + Z ** 2)
    return float(_quad(_S_single(K, 1.0, s), rho, zloc, 0.0, RHO, Z))


def record_self_at_star1(K, y_tot=10.0, q=1e-6, nrho=480, nz=960):
    """information (feeds twin T5): the force the UN-SUBTRACTED record quadrature returns at
    star 1 on the record's CoM-symmetric grid (inner cut 1e-3 r0).  For an isolated cloud this
    must be zero; the number is the record grid's spurious self-force."""
    Mt = 1.0
    M1, M2 = Mt / (1 + q), q * Mt / (1 + q)
    r0 = math.sqrt(Mt / y_tot)
    z1 = -r0 / 2
    rmax = 3.0e3 * max(r0, 1.0)
    rho = np.logspace(math.log10(1e-3 * r0), math.log10(rmax), nrho)
    zp = np.logspace(math.log10(1e-3 * r0), math.log10(rmax), nz // 2)
    z = np.concatenate([-zp[::-1], zp])
    RHO, Z = np.meshgrid(rho, z, indexing="ij")
    S, _, _ = _S_full(K, M1, M2, z1, -z1, RHO, Z)
    return float(_quad(S, rho, z, z1, RHO, Z))


def F1_single(K, y_tot=10.0, q=1e-6):
    """the analytic isolated-cloud force of the big star at separation r0."""
    Mt = 1.0
    M1 = Mt / (1 + q)
    r0 = math.sqrt(Mt / y_tot)
    return float((float(K.nu(M1 / r0 ** 2)) - 1.0) * M1 / r0 ** 2)


def deep_factor(q):
    """the record's kernel-independent deep-MOND factors: (per-star, total-mass)."""
    return H.deep_factors(q)


# -------------------------------------------------------------------------------------------------
# benchmark validation (all C-B gates) -- run BEFORE any band number
# -------------------------------------------------------------------------------------------------
def prepare_c2(name, verbose=True):
    K = H.KERNELS[name]
    val_err = []
    for yv in (1.0, 10.0):
        e = eps_ex_subtracted(K, yv, 1e-6)
        val_err.append(abs((1 + e) / float(K.nu(yv)) - 1.0))
    F_HI, rows = rows_at(K, NRHO_HI, NZ_HI)
    F_LO, rows_lo = rows_at(K, NRHO_LO, NZ_LO)
    with np.errstate(invalid="ignore", divide="ignore"):
        d_rel = np.abs(F_HI - F_LO) / np.maximum(np.abs(F_HI), 1e-12)
        same_sign = np.all(np.sign(F_HI) == np.sign(F_LO))
        finite = np.all(np.isfinite(F_HI)) and np.all(np.isfinite(F_LO))
    d_med = np.abs(F_HI - F_LO) / np.maximum(np.abs(F_HI), 1e-12)
    quad_ok = val_err[0] < 0.01 and val_err[1] < 0.05
    conv_ok = bool(np.nanmax(d_rel) < 0.05 and same_sign and finite
                   and float(np.nanmax(d_med)) < 0.02)
    dps = [deep_factor(q)[0] for q in Q_BENCH]
    dtm = [deep_factor(q)[1] for q in Q_BENCH]
    deep_ok = bool(1.68 < min(dps) < max(dps) < 1.82 and 1.24 < min(dtm) < max(dtm) < 1.29)
    pos_ok = bool(np.all(np.isfinite(F_HI)) and np.all(F_HI > 0)
                  and np.all(np.isfinite(F_LO)) and np.all(F_LO > 0)
                  and np.all(F_HI > 1.0) and np.all(F_LO > 1.0))
    valid = bool(quad_ok and conv_ok and pos_ok)
    F_TM = np.maximum(F_HI, 1.0) if valid else None
    c2 = dict(F_TM=F_TM, rows=rows, rows_lo=rows_lo, F_HI=F_HI, F_LO=F_LO,
              deep_ok=deep_ok, val_err=val_err, quad_ok=bool(quad_ok), conv_ok=conv_ok,
              conv_rel=float(np.nanmax(d_rel)), med_rel=float(np.nanmax(d_med)),
              same_sign=bool(same_sign), finite=bool(finite), pos_ok=pos_ok, valid=valid,
              dps=dps, dtm=dtm)
    if verbose:
        info(f"BENCH {K.name}: q->0 control {val_err[0]:.6f} at y=1 / {val_err[1]:.6f} at y=10 "
             f"(bars 0.01 / 0.05)")
        info(f"BENCH {K.name}: f_tm medians 480x960 = "
             + ", ".join(f"{v:+.6f}" for v in F_HI))
        info(f"BENCH {K.name}: f_tm medians 960x1920 = "
             + ", ".join(f"{v:+.6f}" for v in F_LO))
        info(f"BENCH {K.name}: max row rel change {np.nanmax(d_rel):.5f}, max median rel change "
             f"{np.nanmax(d_med):.5f}, same sign {same_sign}")
    return c2


def benchmark_gates():
    P("")
    P("=" * 100)
    P("BENCHMARK -- derived monopole subtraction, its own controls (FROZEN_CRITERIA section 5)")
    P("=" * 100)
    C2 = {}
    for name in ("kaqual", "routea"):
        C2[name] = prepare_c2(name)

    # C-B1 / C-B1R
    check(C2["kaqual"]["quad_ok"],
          "C-B1 q->0 control in K-AQUAL (record PART C2b bars 0.01 / 0.05)",
          f"|exact/nu-1| = {C2['kaqual']['val_err'][0]:.6f} at y=1, "
          f"{C2['kaqual']['val_err'][1]:.6f} at y=10")
    check(C2["routea"]["quad_ok"],
          "C-B1R the identical code on K-ROUTEA passes the same q->0 bars",
          f"{C2['routea']['val_err'][0]:.6f} / {C2['routea']['val_err'][1]:.6f}")
    # C-B2
    check(C2["kaqual"]["conv_ok"],
          "C-B2 resolution doubling in K-AQUAL (480x960 vs 960x1920)",
          f"max row rel change {C2['kaqual']['conv_rel']:.5f} (bar 0.05), max median rel change "
          f"{C2['kaqual']['med_rel']:.5f} (bar 0.02), same sign {C2['kaqual']['same_sign']}")
    check(C2["routea"]["conv_ok"],
          "C-B2R resolution doubling in K-ROUTEA (same instrument)",
          f"max row rel change {C2['routea']['conv_rel']:.5f}, same sign {C2['routea']['same_sign']}")
    # C-B3 Route A fidelity to the record's printed medians
    d3 = float(np.max(np.abs(C2["routea"]["F_HI"] - RECORD_ROUTE_A_MEDIANS)))
    check(d3 <= 0.03,
          "C-B3 Route A fidelity: this benchmark reproduces the record's printed f_tm rows",
          "max |d| = %.5f (bar 0.03); ours %s vs record %s"
          % (d3, ", ".join(f"{v:.3f}" for v in C2["routea"]["F_HI"]),
             ", ".join(f"{v:.3f}" for v in RECORD_ROUTE_A_MEDIANS)))
    # C-B4 deep-MOND limit
    d4 = {}
    for name in ("kaqual", "routea"):
        K = H.KERNELS[name]
        for q in (0.3, 1.0):
            target = deep_factor(q)[1]
            got = f_tm_of(K, 1e-3, q)
            d4[(name, q)] = abs(got / target - 1.0)
    check(max(d4.values()) <= 0.02,
          "C-B4 deep-MOND limit: f_tm(1e-3) approaches the analytic total-mass factor",
          "; ".join(f"{n} q={q}: ratio-1 {d4[(n, q)]:+.5f}" for n, q in d4) + " (bar 0.02)")
    # C-B5 self-force zero
    d5 = {name: self_quadrature(H.KERNELS[name]) for name in ("kaqual", "routea")}
    check(max(abs(v) for v in d5.values()) <= 1e-12,
          "C-B5 self-cloud quadrature at its own centre vanishes by symmetry",
          "; ".join(f"{n}: {v:+.2e}" for n, v in d5.items()) + " (bar 1e-12)")
    # information for twin T5: the UN-SUBTRACTED record-grid self-force at star 1
    rec_self = {name: record_self_at_star1(H.KERNELS[name]) for name in ("kaqual", "routea")}
    rec_f1 = {name: F1_single(H.KERNELS[name]) for name in ("kaqual", "routea")}
    info("record grid (CoM-symmetric, inner 1e-3 r0) self-force at star 1, y=10 q=1e-6: "
         + "; ".join(f"{n} {rec_self[n]:+.6f} vs F1 {rec_f1[n]:.6f} "
                     f"({abs(rec_self[n])/rec_f1[n]:.2f}x)" for n in rec_self))
    # C-B6 deep factors
    ok6 = all(c["deep_ok"] for c in C2.values())
    check(ok6, "C-B6 deep-MOND composition factors (record C2a, kernel-independent)",
          f"per-star {min(C2['kaqual']['dps']):.3f}-{max(C2['kaqual']['dps']):.3f}, "
          f"total-mass {min(C2['kaqual']['dtm']):.3f}-{max(C2['kaqual']['dtm']):.3f} "
          f"(bars 1.68-1.82 / 1.24-1.29)")
    # C-B7 positivity
    check(all(c["pos_ok"] for c in C2.values()),
          "C-B7 all f_tm rows finite and positive; medians > 1 after clipping",
          "; ".join(f"{n}: medians {', '.join(f'{v:.3f}' for v in c['F_HI'])}" for n, c in C2.items()))
    # C-B8 box / inner robustness
    probes = ((10.0, 0.3), (10.0, 1.0), (3.162, 0.5), (31.6, 0.7))
    d8 = {}
    for name in ("kaqual", "routea"):
        K = H.KERNELS[name]
        for yv, q in probes:
            base = f_tm_of(K, yv, q)
            v1 = f_tm_of(K, yv, q, rmax_fac=1.0e4)
            v2 = f_tm_of(K, yv, q, inner=1.0e-4)
            d8[(name, yv, q)] = max(abs(v1 / base - 1.0), abs(v2 / base - 1.0))
    check(max(d8.values()) < 0.05,
          "C-B8 box/inner robustness (rmax 3e3->1e4 r0; inner 1e-5->1e-4 r0)",
          "max rel change %.5f over %d probes (bar 0.05)"
          % (max(d8.values()), len(d8)))
    return C2, dict(C_B1=C2["kaqual"]["val_err"], C_B1R=C2["routea"]["val_err"],
                    C_B2=C2["kaqual"]["conv_rel"], C_B2_med=C2["kaqual"]["med_rel"],
                    C_B3=d3, C_B4=float(max(d4.values())), C_B5=d5,
                    C_B5_record=rec_self, C_B5_F1=rec_f1,
                    C_B6=ok6, C_B7=all(c["pos_ok"] for c in C2.values()),
                    C_B8=float(max(d8.values())))


# =================================================================================================
# HARNESS -- the record's Amendment-10 construction, imported unchanged
# =================================================================================================
def run_c5():
    P("")
    P("=" * 100)
    P("C5 -- HARNESS FIDELITY (first kill): the unmodified harness, its own kernel, base seeds")
    P("=" * 100)
    ctl = H.compute_run("routea", battery_on=False)
    devs = {}
    for f in H.A0:
        L, U = H.band_of(ctl["RES"], f)
        devs[f] = dict(floor=float(L), floor_pin=H.REGISTERED_BAND[f][0],
                       d_floor=float(abs(L - H.REGISTERED_BAND[f][0])),
                       top=float(U), top_pin=H.REGISTERED_BAND[f][1],
                       d_top=float(abs(U - H.REGISTERED_BAND[f][1])))
    ok = all(v["d_floor"] <= 1e-4 and v["d_top"] <= 1e-4 for v in devs.values())
    check(ok, "C5 harness fidelity: the four registered anchors reproduced (base seeds)",
          "; ".join(f"{f} floor {v['floor']:.6f} (pin {v['floor_pin']:.4f}, d {v['d_floor']:.2e}) "
                    f"top {v['top']:.6f} (pin {v['top_pin']:.4f}, d {v['d_top']:.2e})"
                    for f, v in devs.items()))
    return ctl, devs, ok


def run_harness_gates(D, C2):
    P("")
    P("HARNESS CONTROLS")
    g = D["gates"]
    check(max(g["V2q"], g["V2a"]) <= 5e-3, "C-V2 isolated-MOND limit of the solver",
          f"QUMOND {g['V2q']:.2e}, AQUAL {g['V2a']:.2e} (bar 5e-3)")
    ok3 = all(g[f"V3ok_{f}"] for f in H.A0)
    check(ok3, "C-V3 saturation vs the analytic tensor (Amendment-10 V3 as written)",
          "; ".join(f"{f} par {g[f'V3par_{f}']:.2e} perp {g[f'V3perp_{f}']:.2e}, "
                    f"max angular {g[f'V3max_{f}']:.2e}" for f in H.A0))
    check(g["V4"] <= 5e-3, "C-V4 half-resolution re-solve", f"moves {g['V4']:.2e} (bar 5e-3)")

    before = len(H.FAIL)
    c1 = H.c1_check()
    check(len(H.FAIL) == before, "C1 kernel identity and derivative (harness check)",
          f"sympy {c1['r1']}/{c1['r2']}, round-trip {c1['roundtrip']:.2e}, FD {c1['fd_rel']:.2e}")
    before = len(H.FAIL)
    H.c7_check()
    check(len(H.FAIL) == before, "C7 pair-sample identity (same seed, bit-equal arrays)")

    gall = [r[c]["g"] for f in H.A0 for r in D["RES"][f] for c in r
            if c in ("perstar", "totalmass", "corrected")]
    check(0.90 < min(gall) and max(gall) < 1.50, "C9 interior-argmin guard",
          f"all fitted gamma_hat in [{min(gall):.4f}, {max(gall):.4f}]")
    return dict(V2=[g["V2q"], g["V2a"]], V3ok=ok3, V4=g["V4"], C1=c1,
                C7=True, C9=[min(gall), max(gall)])


# ---- continuous-vertex diagnostic (declared, not the band endpoint) -----------------------------
RAW_VERTICES = []


def _fit_gamma_vertex(med_d, sig_d, mod, grid):
    out = ORIG_FIT(med_d, sig_d, mod, grid)
    mod_med, mod_sig = mod
    sig = np.sqrt(sig_d ** 2 + mod_sig ** 2)
    ok = np.isfinite(med_d) & np.isfinite(sig) & np.all(np.isfinite(mod_med), 0)
    anc, dep = ok & wbp.ANCHOR, ok & ~wbp.ANCHOR
    if anc.sum() < 1 or dep.sum() < 2:
        anc, dep = ok, ok
    da, sa, Ma = med_d[anc], sig[anc], mod_med[:, anc]
    dd, sd, Md = med_d[dep], sig[dep], mod_med[:, dep]
    k_hat = (Ma * da / sa ** 2).sum(1) / (Ma ** 2 / sa ** 2).sum(1)
    vk = 1.0 / (Ma ** 2 / sa ** 2).sum(1)
    A = (Md ** 2 / sd ** 2).sum(1) + 1.0 / vk
    B = (Md * dd / sd ** 2).sum(1) + k_hat / vk
    chi2 = ((dd ** 2 / sd ** 2).sum() + k_hat ** 2 / vk) - B ** 2 / A
    i0 = int(np.argmin(chi2))
    if 0 < i0 < len(grid) - 1:
        y0, y1, y2 = chi2[i0 - 1], chi2[i0], chi2[i0 + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        vertex = float(grid[i0] + off * (grid[1] - grid[0]))
    else:
        vertex = float(grid[i0])
    RAW_VERTICES.append(vertex)
    return out


ORIG_FIT = None


def continuous_top(D, F_TM):
    """declared diagnostic: the parabolic vertex of the corrected-grade chi2, debiased.
    Never the band endpoint; FROZEN_CRITERIA section 6."""
    global ORIG_FIT
    ORIG_FIT = wbp.fit_gamma
    wbp.fit_gamma = _fit_gamma_vertex
    out = {}
    try:
        for f in H.A0:
            RAW_VERTICES.clear()
            r = H.one_seed(D["K"], H.G_of(), D["SOLVE"], F_TM, f, H.footing_seed(f, 4242),
                           base=True, comps=("perstar", "totalmass", "corrected"))
            raw = RAW_VERTICES[-2]
            out[f] = dict(raw_vertex=float(raw), bias=float(r["bias"]),
                          vertex=float(raw - r["bias"]),
                          grid_endpoint=float(r["corrected"]["g"]),
                          delta_grid=float(r["corrected"]["g"] - (raw - r["bias"])))
    finally:
        wbp.fit_gamma = ORIG_FIT
    return out


# =================================================================================================
# GRADING
# =================================================================================================
def grade_bands(D, C2):
    B = H.bands_of(D)
    grad = {}
    for f in H.A0:
        b = B[f]
        frozen = H.FROZEN_ASYMPTOTE[f]
        pipe = float(H.TA_of(f)["gamma_v"])
        inside = bool(b["lo"] <= frozen <= b["hi"])
        inside_pipe = bool(b["lo"] <= pipe <= b["hi"])
        grad[f] = dict(
            L=b["L"], U=b["U"], lo=b["lo"], hi=b["hi"], formed=b["formed"],
            top_evaluable=b["top_evaluable"], sg_L=b["sg_L"], sg_U=b["sg_U"],
            battery_centre_L=b["battery_centre_L"], battery_rms_L=b["battery_rms_L"],
            battery_centre_U=b["battery_centre_U"], battery_rms_U=b["battery_rms_U"],
            n_seeds=b["n_seeds"], perstar=b["perstar"],
            asymptote_frozen=frozen, asymptote_pipeline_a0=pipe,
            inside=inside, inside_pipeline_a0=inside_pipe,
            d_floor=frozen - b["L"], d_top=frozen - b["hi"],
            n_sg_floor=(frozen - b["L"]) / b["sg_L"],
            n_sg_top=(frozen - b["hi"]) / b["sg_U"] if b["top_evaluable"] else None,
            d_floor_pipe=pipe - b["L"], d_top_pipe=pipe - b["hi"],
        )
    ins = [grad[f]["inside"] for f in H.A0]
    ins_p = [grad[f]["inside_pipeline_a0"] for f in H.A0]
    formed = all(grad[f]["formed"] and grad[f]["top_evaluable"] for f in H.A0)
    if not formed:
        grade_word = "OPEN"
        why = "the corrected TOP is not above the FLOOR on at least one footing"
    elif ins != ins_p:
        grade_word = "OPEN"
        why = ("knife-edge: the frozen asymptote and the pipeline-a0 recomputation give "
               "different membership, " + str(ins) + " vs " + str(ins_p))
    elif all(ins):
        grade_word = "BAND-IN"
        why = "the K-AQUAL asymptote lies inside the K-AQUAL band on BOTH footings"
    elif not any(ins):
        grade_word = "BAND-OUT"
        why = "the K-AQUAL asymptote lies outside the K-AQUAL band on BOTH footings"
    else:
        grade_word = "OPEN"
        why = "one footing inside, one outside; footings are never pooled, so no single grade"
    return B, grad, grade_word, why


# =================================================================================================
# DERIVE
# =================================================================================================
def run_derive():
    P("=" * 100)
    P("QW8_BAND_TOP -- the missing upper endpoint of the G2 band, in the record's own kernel")
    P(f"  harness {HARNESS_REL} sha256 {HARNESS_SHA}")
    P(f"  a0 canonical {H.A0['canonical']:.6e} / alt {H.A0['alt']:.6e} m s^-2")
    P(f"  kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    P("=" * 100)

    # ---- 1. C5 first (first kill)
    ctl, c5_devs, c5_ok = run_c5()

    # ---- 2. the benchmark and its own gates, BEFORE any band number
    C2, bg = benchmark_gates()
    bench_ok = (C2["kaqual"]["quad_ok"] and C2["kaqual"]["conv_ok"]
                and C2["routea"]["quad_ok"] and C2["routea"]["conv_ok"])
    if not bench_ok:
        word = "TOP-IMPOSSIBLE"
        why = ("the K-AQUAL monopole-subtracted benchmark fails C-B1 (q->0) or C-B2 "
               "(resolution doubling); no TOP can be furnished in this kernel")
        return finish(None, None, C2, bg, ctl, c5_devs, c5_ok, None, None, word, why,
                      "N/A -- benchmark failed before any band number was quoted", {})

    # ---- 3. the record's own C2 in K-AQUAL (information: the original obstruction, re-run)
    P("")
    P("INFORMATION -- the record's own PART C2 quadrature in K-AQUAL (the QW8_BAND_KAQUAL finding,")
    P("re-run here from the imported original; it is NOT used for any band number)")
    orig_kaqual = H.part_c2(H.KERNELS["kaqual"], quiet=False)

    # ---- 4. the K-AQUAL band with the derived benchmark (the patched part_c2)
    P("")
    P("=" * 100)
    P("THE K-AQUAL BAND with the derived monopole-subtracted benchmark")
    P("=" * 100)
    orig_part_c2 = H.part_c2
    H.part_c2 = lambda K, quiet=False: C2["kaqual"]
    try:
        D = H.compute_run("kaqual", battery_on=True)
    finally:
        H.part_c2 = orig_part_c2
    H.TA_GLOBAL = D["TA"]

    hg = run_harness_gates(D, C2)
    B, grad, grade_word, grade_why = grade_bands(D, C2)

    # ---- 5. continuous-vertex diagnostic
    cont = continuous_top(D, C2["kaqual"]["F_TM"])

    # ---- 6. the word
    top_exists = all(grad[f]["top_evaluable"] and grad[f]["U"] > grad[f]["L"] for f in H.A0)
    all_gates = (not FAIL) and (not H.FAIL)
    if c5_ok and bench_ok and top_exists and all_gates:
        word = "TOP-COMPUTED"
        why = ("the derived monopole-subtracted benchmark passes its own q->0 control, its "
               "resolution-doubling check and the record-Route-A fidelity control, and the "
               "benchmark-corrected TOP exists above the FLOOR on both footings")
    elif not c5_ok:
        word = "OPEN"
        why = "the first kill (C5) fired: the unmodified harness does not reproduce the anchors"
    elif not top_exists:
        word = "OPEN"
        why = "the corrected TOP is not above the FLOOR on at least one footing"
    else:
        word = "OPEN"
        why = "a gating control failed; see FAILED list"
    return finish(D, B, C2, bg, ctl, c5_devs, c5_ok, grad, grade_word, word, why,
                  grade_why, cont, orig_kaqual)


def finish(D, B, C2, bg, ctl, c5_devs, c5_ok, grad, grade_word, word, why, grade_why, cont,
           orig_kaqual=None):
    P("")
    P("=" * 100)
    P("RESULT")
    P("=" * 100)
    P(f"  WORD: {word}")
    P(f"  because: {why}")
    if grad is not None:
        for f in H.A0:
            g = grad[f]
            P(f"  [{f}] K-AQUAL BAND [floor, top] = [{g['lo']:.6f}, {g['hi']:.6f}] "
              f"(width {g['hi']-g['lo']:.6f}); floor {g['L']:.6f} +- {g['sg_L']:.6f}, "
              f"top {g['U']:.6f} +- {g['sg_U']:.6f}")
            P(f"  [{f}] 6-seed beside: floor centre {g['battery_centre_L']:.6f} rms "
              f"{g['battery_rms_L']:.6f}; top centre {g['battery_centre_U']:.6f} rms "
              f"{g['battery_rms_U']:.6f} (not the endpoint)")
            P(f"  [{f}] registered K-ROUTEA band "
              f"[{H.REGISTERED_BAND[f][0]:.4f}, {H.REGISTERED_BAND[f][1]:.4f}] -> "
              f"floor shift {g['L']-H.REGISTERED_BAND[f][0]:+.6f}, "
              f"top shift {g['U']-H.REGISTERED_BAND[f][1]:+.6f}")
            P(f"  [{f}] asymptote frozen {g['asymptote_frozen']:.9f}: "
              + ("INSIDE" if g["inside"] else "OUTSIDE")
              + f"; above floor {g['d_floor']:+.6f} ({abs(g['n_sg_floor']):.2f} sigma_floor), "
              f"to top {g['d_top']:+.6f}" +
              (f" ({abs(g['n_sg_top']):.2f} sigma_top)" if g['n_sg_top'] is not None else ""))
            P(f"  [{f}] asymptote at pipeline a0 {g['asymptote_pipeline_a0']:.9f}: "
              + ("INSIDE" if g["inside_pipeline_a0"] else "OUTSIDE")
              + f"; to top {g['d_top_pipe']:+.6f}")
        P(f"  GRADE: {grade_word}")
        P(f"  because: {grade_why}")
    P("")
    P(f"CONTROLS: {NCHK[0]-len(FAIL)}/{NCHK[0]} passed" + ("" if not FAIL else f"; FAILED {FAIL}"))
    P("")

    # ---- results JSON (strict JSON; repo-relative paths only)
    results = dict(
        lane="QW8_BAND_TOP", wave="qwen_4_push 2026-12-12",
        harness=dict(path=HARNESS_REL, sha256=HARNESS_SHA),
        constants=dict(a0=H.A0, g_ext=H.GEXT, x_e=H.XE, kappa="1/2; 5.41 and L* FITTED"),
        frozen_asymptote=H.FROZEN_ASYMPTOTE, registered_band=H.REGISTERED_BAND,
        benchmark_gates=bg,
        C2_kaqual={k: (v.tolist() if hasattr(v, "tolist") else v)
                   for k, v in (C2["kaqual"] if C2 else {}).items()},
        C2_routea={k: (v.tolist() if hasattr(v, "tolist") else v)
                   for k, v in (C2["routea"] if C2 else {}).items()},
        record_quadrature_kaqual=(None if orig_kaqual is None else
                                  {k: (v.tolist() if hasattr(v, "tolist") else v)
                                   for k, v in orig_kaqual.items()}),
        C5=dict(devs=c5_devs, ok=bool(c5_ok)),
        bands=(B if B is not None else None),
        grading=(grad if grad is not None else None),
        grade_word=grade_word, grade_because=grade_why,
        word=word, word_because=why,
        continuous_diagnostic=cont,
        rows=(None if D is None else D["RES"]),
        gates=(None if D is None else D["gates"]),
        partA=(None if D is None else D["TA"]),
        failed_checks=list(FAIL) + list(H.FAIL), n_checks=NCHK[0],
        termination=("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                     "footings never pooled; adopts nothing; changes no gate word."),
    )
    js = json.dumps(H._clean_json(results), indent=1, default=float) + "\n"
    (HERE / "QW8_BAND_TOP_results.json").write_text(js)

    term = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
            "pooled; adopts nothing; changes no gate word.")
    P(f"[wall {time.time()-T_START:.1f} s]")
    P(term)
    text = OUT.text()
    if not text.rstrip().endswith(term):
        text = text.rstrip() + "\n" + term + "\n"
    (HERE / "qw8bt.out").write_text(text)
    sys.exit(0 if word == "TOP-COMPUTED" else 1)


# =================================================================================================
# TWINS -- each asserts something FALSE and must FAIL on content (exit 1)
# =================================================================================================
def load_results():
    p = HERE / "QW8_BAND_TOP_results.json"
    if not p.exists():
        print("TWIN ERROR: QW8_BAND_TOP_results.json missing; run derive first")
        sys.exit(2)
    return json.loads(p.read_text())


def run_twin(t):
    R = load_results()
    if t == "T1":
        P("ASSERTION: 'the record's un-subtracted PART C2 quadrature is valid in K-AQUAL'")
        q = R["record_quadrature_kaqual"]
        P(f"  q->0 control {q['val_err'][0]:.4f} at y=1 / {q['val_err'][1]:.4f} at y=10 "
          f"(bars 0.01 / 0.05); f_tm 480x960 {['%.3f' % v for v in q['F_HI']]}; "
          f"valid {q['valid']}")
        ok = bool(q["valid"])
    elif t == "T2":
        P("ASSERTION: 'the K-AQUAL f_tm equals the Route A f_tm to 10 %'")
        a = np.array(R["C2_kaqual"]["F_HI"]); b = np.array(R["C2_routea"]["F_HI"])
        rel = np.abs(a - b) / np.abs(b)
        P(f"  K-AQUAL {['%.3f' % v for v in a]}; Route A {['%.3f' % v for v in b]}; "
          f"max relative disagreement {float(np.max(rel)):.3f}")
        ok = bool(np.max(rel) <= 0.10)
    elif t == "T3":
        P("ASSERTION: 'the K-AQUAL band equals the K-ROUTEA band to 1e-4 on both footings'")
        worst = 0.0
        for f in ("canonical", "alt"):
            L = R["grading"][f]["L"]; U = R["grading"][f]["U"]
            Lp, Up = R["registered_band"][f]
            worst = max(worst, abs(L - Lp), abs(U - Up))
            P(f"  {f}: K-AQUAL [{L:.6f}, {U:.6f}] vs registered [{Lp:.4f}, {Up:.4f}], "
              f"|d| floor {abs(L-Lp):.6f} top {abs(U-Up):.6f}")
        P(f"  worst |d| {worst:.6f}")
        ok = worst <= 1e-4
    elif t == "T4":
        P("ASSERTION: 'the benchmark correction is a no-op: TOP = FLOOR'")
        worst = max(abs(R["grading"][f]["U"] - R["grading"][f]["L"]) for f in ("canonical", "alt"))
        for f in ("canonical", "alt"):
            P(f"  {f}: floor {R['grading'][f]['L']:.6f}, top {R['grading'][f]['U']:.6f}, "
              f"|top-floor| {abs(R['grading'][f]['U']-R['grading'][f]['L']):.6f}")
        ok = worst <= 1e-4
    elif t == "T5":
        P("ASSERTION: 'the self-cloud quadrature is negligible at star 1 in K-AQUAL "
          "(< 1 % of the phantom force)'")
        s = R["benchmark_gates"]["C_B5_record"]["kaqual"]
        ref = R["benchmark_gates"]["C_B5_F1"]["kaqual"]
        P(f"  self-quadrature at star 1 on the record grid = {s:+.6f}; "
          f"single-star phantom force F1 = {ref:.6f}; ratio {abs(s)/ref:.2f}")
        ok = abs(s) / ref < 0.01
    elif t == "T6":
        P("ASSERTION: 'the K-AQUAL band has no TOP'")
        te = all(R["grading"][f]["top_evaluable"] for f in ("canonical", "alt"))
        P(f"  top_evaluable canonical {R['grading']['canonical']['top_evaluable']} / "
          f"alt {R['grading']['alt']['top_evaluable']}; tops "
          f"{R['grading']['canonical']['U']:.6f} / {R['grading']['alt']['U']:.6f}")
        ok = not te
    else:
        P(f"unknown twin {t}")
        sys.exit(2)
    if ok:
        P("  [FAIL] twin passed: the criteria are wrong (see DEPARTURES)")
        sys.exit(0)
    P("  [BITES] assertion contradicted by the computed numbers -- exit 1")
    sys.exit(1)


# =================================================================================================
# CONTROL -- rerun the q->0 control and one resolution probe; must exit 0
# =================================================================================================
def run_control():
    R = load_results()
    K = H.KERNELS["kaqual"]
    errs = []
    for i, yv in enumerate((1.0, 10.0)):
        e = eps_ex_subtracted(K, yv, 1e-6)
        got = abs((1 + e) / float(K.nu(yv)) - 1.0)
        want = R["C2_kaqual"]["val_err"][i]
        errs.append(abs(got - want))
        print(f"  q->0 y={yv}: rerun {got:.6f}, stored {want:.6f}, |d| {abs(got-want):.2e}")
    f_hi = f_tm_of(K, 10.0, 1.0)
    f_lo = f_tm_of(K, 10.0, 1.0, nrho=NRHO_LO, nz=NZ_LO)
    want_hi = R["C2_kaqual"]["rows"][2][3]          # y=10 row, q=1.0 (last q)
    want_lo = R["C2_kaqual"]["rows_lo"][2][3]
    d1 = abs(f_hi - want_hi)
    d2 = abs(f_lo - want_lo)
    print(f"  f_tm y=10 q=1: 480 {f_hi:.6f} vs {want_hi:.6f} (|d| {d1:.2e}); "
          f"960 {f_lo:.6f} vs {want_lo:.6f} (|d| {d2:.2e})")
    ok = max(errs) <= 1e-3 and d1 <= 1e-3 and d2 <= 1e-3
    print("CONTROL " + ("PASS -- exit 0" if ok else "FAIL -- exit 1"))
    sys.exit(0 if ok else 1)


# =================================================================================================
def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "derive"
    if mode == "derive":
        sys.stdout = OUT
        try:
            run_derive()
        except Exception:
            text = OUT.text()
            (HERE / "qw8bt.out").write_text(text)
            raise
    elif mode == "twin":
        run_twin(sys.argv[2])
    elif mode == "control":
        run_control()
    else:
        print(f"unknown mode {mode}")
        sys.exit(2)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

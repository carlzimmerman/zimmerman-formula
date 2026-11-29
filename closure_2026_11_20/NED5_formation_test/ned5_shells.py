#!/usr/bin/env python3
"""NED5 gated hybrid shells (FROZEN_CRITERIA.md section 1).

GCR1's self-gravitating collapse (loop as copied in NED3 / NED4 from gcr1_lib.py::collapse), with every shell split
into a dust shell and a gas shell, and the key No^3 / rb switching each dust shell between STIFF (Newtonian only) and
SOFT (Newtonian plus PAY1's support A = g_h / (1 - g_h / a0), with FLD1's wall). gcr1_lib is imported read-only.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
"""
import os
import sys
import json
import math
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "closure_2026_11_20" / "GCR1_gated_collapse_run"))
import gcr1_lib as GL  # noqa: E402

G, PI, TU, EPS = GL.G, GL.PI, GL.TU, GL.EPS
TWO_PI = 2 * PI
ZS = (2.8, 2.5, 2.29, 2.2, 1.0, 0.3, 0.0)
FW, RS = 1.2, 0.3                                      # FLD1's wall
GH_CLIP = 0.999999
NB = 400
LEDGES = np.linspace(math.log(0.01), math.log(3.0e4), NB + 1)
LCEN = 0.5 * (LEDGES[1:] + LEDGES[:-1])
DLN = LEDGES[1] - LEDGES[0]
_SB = 0.1 / DLN
_KX = np.arange(-int(math.ceil(5 * _SB)), int(math.ceil(5 * _SB)) + 1)
KERN = np.exp(-0.5 * (_KX / _SB) ** 2)
KERN /= KERN.sum()
MAX_STEPS = 4_000_000


def rho_de_units(foot):
    a0 = GL.FOOT[foot]
    rho = 4 * a0 ** 2 / (GL.G_SI * GL.C_SI ** 2)                  # kg / m^3
    return rho * GL.KPC_M ** 3 / GL.MSUN_KG                       # Msun / kpc^3


def gas_density(rg, mg):
    """Kernel-smoothed gas density (Msun/kpc^3) on the bin centres (ln r)."""
    idx = np.clip(np.searchsorted(LEDGES, np.log(np.maximum(rg, 1e-30))) - 1, 0, NB - 1)
    h = np.bincount(idx, weights=mg, minlength=NB)
    sm = np.convolve(h, KERN, mode="same") / DLN
    return sm / (4 * PI * np.exp(3 * LCEN))


def enclosed(r, mass, o, ms):
    """Enclosed mass at each shell (sorted cumsum minus half its own), with exact ties averaged (twins)."""
    rs = r[o]
    cm = np.cumsum(ms) - 0.5 * ms
    eq = np.where(rs[1:] == rs[:-1])[0]
    if len(eq):
        av = 0.5 * (cm[eq] + cm[eq + 1])
        cm[eq] = av
        cm[eq + 1] = av
    out = np.empty_like(r)
    out[o] = cm
    return out


def run(foot, lM, zi=10.0, mode="graded", lxc=None, half=False, zs=ZS, static=None, support_sign=1.0, out=None):
    """mode: 'graded' (key with log10 X_c = lxc), 'off' (never soft), 'on' (all dust soft from the start).
    static: None for the cosmological run; for C-STATIC a dict(n=500, xlo=1, xhi=30, tgyr=1)."""
    T0 = time.time()
    if static is not None:
        mode = "on"                                             # C-STATIC: every dust shell is soft
    cos = GL.Cosmo(foot)
    a0 = GL.a0_units(foot)
    rhoDE = rho_de_units(foot)
    Mb = 10 ** lM
    eta, dtmax_myr = (0.025, 0.5) if half else (0.05, 1.0)
    eps2 = EPS * EPS
    if static is None:
        N = GL.N_SHELLS
        sc = (Mb / 1e11) ** (1 / 3)
        Xmin, Xmax = 180.0 * sc, 8000.0 * sc
        X = np.geomspace(Xmin, Xmax, N)
        dl = math.log(Xmax / Xmin) / (N - 1)
        b = np.concatenate([[X[0] * math.exp(-dl / 2)], np.sqrt(X[1:] * X[:-1]), [X[-1] * math.exp(dl / 2)]])
        m = cos.rho_m0 * 4 * PI / 3 * (b[1:] ** 3 - b[:-1] ** 3)
        Mcore = cos.rho_m0 * 4 * PI / 3 * b[0] ** 3
        mass = np.concatenate([cos.fd * m, (1 - cos.fd) * m])
        a_i = 1.0 / (1.0 + zi)
        t_i = cos.t_of_a(a_i)
        t_end = cos.t_of_a(1.0)
        r = np.concatenate([a_i * X, a_i * X])
        v = cos.H(a_i) * r
        H02 = cos.H0 ** 2
        Msoft_core = 0.0
    else:                                                       # C-STATIC: the law's layout at rest, all soft, no gas
        N = static["n"]
        rM = math.sqrt(G * Mb / a0)
        rb_ = np.geomspace(static["xlo"] * rM, static["xhi"] * rM, N + 1)

        def mph(rr):
            gN = G * Mb * rr / (rr * rr + eps2) ** 1.5
            gl = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
            return rr * rr * (gl - gN) / G
        mdust = np.diff(mph(rb_))
        Msoft_core = float(mph(rb_[:1])[0])
        Mcore = Msoft_core
        r = np.sqrt(rb_[1:] * rb_[:-1])
        mass = mdust.copy()
        v = np.zeros(N)
        t_i, t_end = 0.0, static["tgyr"] / TU
        H02 = 0.0
        m = None
    ND = N
    isd = np.zeros(len(r), bool)
    isd[:ND] = True
    soft = np.zeros(len(r), bool)
    if mode == "on" or static is not None:
        soft[:ND] = True
    turned = np.zeros(ND, bool)
    norb = np.zeros(ND)
    flips = np.full((ND, 3), -np.inf)                            # times of the last three state changes
    supp = np.zeros(len(r))

    def accel(t, r, soft):
        if static is None:
            a = cos.a_of_t(t)
            hom = cos.OL * H02 - cos.Or * H02 * a ** -4
        else:
            hom = 0.0
        o = np.argsort(r, kind="stable")
        ms = mass[o]
        Me = enclosed(r, mass, o, ms)
        g = -G * Mb * r / (r * r + eps2) ** 1.5 - G * (Mcore + Me) * r / np.maximum(r, EPS) ** 3 + hom * r
        A = np.zeros_like(r)
        Ms = np.zeros_like(r)
        if soft.any():
            msoft = np.where(soft, mass, 0.0)
            Ms = enclosed(r, msoft, o, msoft[o]) + Msoft_core
            gh = np.minimum(G * Ms * r / np.maximum(r, EPS) ** 3, GH_CLIP * a0)
            if support_sign > 0:
                A = np.where(soft, gh / (1.0 - gh / a0), 0.0)            # PAY1's support (E2)
            else:
                A = np.where(soft, gh / (1.0 + gh / a0), 0.0)            # PAY1's mutant M1 (C-STATIC twin)
        return g + A, g, A, Ms

    t = t_i
    acc, gnew, A, Ms = accel(t, r, soft)
    steps = 0
    dtmax = dtmax_myr * 1e-3 / TU
    tsn = sorted([(cos.t_of_a(1 / (1 + z)) if static is None else None, z) for z in zs
                  if static is None and 1 / (1 + z) > (1 / (1 + zi))])
    isn = 0
    snaps = {}
    track = []                                                    # C-STATIC: max |dr / r| and rms v / v_c
    r0 = r.copy()
    nwall = 0
    while t < t_end - 1e-12:
        reff = np.sqrt(r * r + eps2)
        dt = eta * min(np.min(reff / np.maximum(np.abs(v), 1e-12)), math.sqrt(np.min(reff / np.maximum(np.abs(acc), 1e-30))))
        dt = min(dt, dtmax, t_end - t)
        v += 0.5 * dt * acc
        r += dt * v
        neg = r < 0
        if neg.any():
            r[neg] = -r[neg]
            v[neg] = -v[neg]
        if soft.any():                                             # FLD1's wall for soft shells (enclosed soft mass of the last force call)
            rw = np.maximum(FW * np.sqrt(G * Ms / a0), RS)
            hit = soft & (r < rw)
            if hit.any():
                r[hit] = 2 * rw[hit] - r[hit]
                v[hit] = np.abs(v[hit])
                nwall += int(hit.sum())
        t += dt
        acc, gnew, A, Ms = accel(t, r, soft)
        v += 0.5 * dt * acc
        steps += 1
        rd, vd = r[:ND], v[:ND]
        turned |= vd <= 0
        norb += np.where(turned, np.sqrt(np.abs(acc[:ND]) / np.maximum(rd, 1e-6)) / TWO_PI * dt, 0.0)
        if mode == "graded" and turned.any():
            rho = gas_density(r[ND:], mass[ND:])
            lrho = np.interp(np.log(np.maximum(rd, 1e-30)), LCEN, np.log10(np.maximum(rho, 1e-300)))
            with np.errstate(divide="ignore"):
                lX = 3 * np.log10(norb) - (lrho - math.log10(rhoDE))
            new = turned & (lX >= lxc)
            ch = new != soft[:ND]
            if ch.any():
                flips[ch, 0:2] = flips[ch, 1:3]
                flips[ch, 2] = t
                soft[:ND] = new
                acc, gnew, A, Ms = accel(t, r, soft)                # forces follow the new state at once
        if static is not None:
            if steps % 20 == 0 or t >= t_end - 1e-12:
                vc = np.sqrt(np.maximum(-gnew * r, 1e-30))
                track.append([t * TU, float(np.max(np.abs(r / r0 - 1))), float(np.sqrt(np.mean((v / vc) ** 2)))])
        while static is None and isn < len(tsn) and t >= tsn[isn][0] - 1e-12:
            snaps[tsn[isn][1]] = snapshot(t, r, v, mass, soft, isd, ND, Mb, Mcore, cos, a0, gnew, A, flips, norb, turned)
            isn += 1
        if steps >= MAX_STEPS:
            break
    res = dict(foot=foot, lM=lM, zi=zi, mode=mode, lxc=lxc, half=half, steps=steps, wall_s=round(time.time() - T0, 1),
               reached_end=bool(t >= t_end - 1e-12), n_wall_reflections=nwall)
    if static is None:
        res["snaps"] = {f"{z:g}": s for z, s in snaps.items()}
        o = np.argsort(r)
        rg = np.geomspace(0.5, 5000.0, 141)
        res["profile_r"] = rg.tolist()
        res["profile_Mtot"] = (np.interp(rg, r[o], np.cumsum(mass[o]) + Mcore, left=Mcore) + Mb).tolist()
        inf = v[:ND] <= 0
        res["r_ta_now"] = float(r[:ND][inf].max()) if inf.any() else 0.0
    else:
        res["track"] = track
        res["max_dr_over_r"] = max(x[1] for x in track)
        res["max_rms_v_over_vc"] = max(x[2] for x in track)
    if out is not None:
        json.dump(res, open(out, "w"), default=float)
    return res


def snapshot(t, r, v, mass, soft, isd, ND, Mb, Mcore, cos, a0, gnew, A, flips, norb, turned):
    rd, vd, md, sd = r[:ND], v[:ND], mass[:ND], soft[:ND]
    o = np.argsort(rd)
    rs, ms, ss = rd[o], md[o], sd[o]
    cd = np.cumsum(ms)
    cs = np.cumsum(np.where(ss, ms, 0.0))
    frac = cs / cd
    ok = (frac >= 0.9) & (rs >= 3.0)
    Rset = float(rs[np.where(ok)[0].max()]) if ok.any() else None
    # total enclosed (all shells, point mass, core) and baryons enclosed (point mass, gas shells, core's gas)
    oa = np.argsort(r)
    ra = r[oa]
    Mtot = np.cumsum(mass[oa]) + Mcore + Mb
    gas = ~isd[oa]
    Mbar = np.cumsum(np.where(gas, mass[oa], 0.0)) + (1 - cos.fd) * Mcore + Mb
    Mdust_all = np.cumsum(np.where(gas, 0.0, mass[oa])) + cos.fd * Mcore

    def at(R, cum, base):
        return float(np.interp(R, ra, cum, left=base))
    rM = math.sqrt(G * Mb / a0)
    vf2 = math.sqrt(G * Mb * a0)
    rta = float(rd[vd <= 0].max()) if (vd <= 0).any() else 0.0
    s = dict(t_gyr=t * TU, R_set=Rset, outermost_soft=float(rd[sd].max()) if sd.any() else None,
             soft_dust_fraction=float(md[sd].sum() / md.sum()), R_ta=rta, r_M=rM,
             Y60=at(60 * rM, Mdust_all, cos.fd * Mcore) / Mb, turned_fraction=float(md[turned].sum() / md.sum()))
    if Rset is not None:
        inside = rd <= Rset
        vc = np.sqrt(G * np.interp(rd, ra, Mtot) / np.maximum(rd, 1e-6))
        w = md * inside
        s["rms_vr_over_vc"] = float(np.sqrt(np.sum(w * (vd / vc) ** 2) / np.sum(w)))
        sw = md * (inside & sd)
        gN_abs = np.abs(gnew[:ND])
        s["A_over_g"] = float(np.sum(sw * np.abs(A[:ND]) / np.maximum(gN_abs, 1e-30)) / max(np.sum(sw), 1e-300))
        t_last = t - 1.0 / TU
        flick = inside & (flips[:, 0] >= t_last)
        s["flicker_fraction"] = float(md[flick].sum() / md[inside].sum())
        lo = max(3.0, rM)
        if Rset > lo:
            rr = np.geomspace(lo, Rset, 30)
            Md = np.array([at(x, Mdust_all, cos.fd * Mcore) for x in rr])
            Mbr = np.array([at(x, Mbar, (1 - cos.fd) * Mcore + Mb) for x in rr])
            gN = G * Mbr / rr ** 2
            gl = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
            Mph = rr * rr * (gl - gN) / G
            s["Q_r"] = (Md / Mph).tolist()
            s["Q_radii"] = rr.tolist()
            s["max_abs_log10_Q"] = float(np.max(np.abs(np.log10(Md / Mph))))
            s["Q_at_Rset"] = float(Md[-1] / Mph[-1])
        Mph_set_bar = at(Rset, Mbar, (1 - cos.fd) * Mcore + Mb)
        gN = G * Mph_set_bar / Rset ** 2
        gl = 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
        s["X_need"] = Rset ** 2 * (gl - gN) / G / Mb
        s["X_have"] = at(Rset, Mdust_all, cos.fd * Mcore) / Mb
        s["T_soft"] = float(0.5 * np.sum(md[inside & sd] * vd[inside & sd] ** 2) / (Mb * vf2))
    return s


def job(args):
    tag, kw = args
    d = HERE / "runs"
    d.mkdir(exist_ok=True)
    res = run(out=str(d / f"{tag}.json"), **kw)
    return tag, res["steps"], res["wall_s"], res["reached_end"]

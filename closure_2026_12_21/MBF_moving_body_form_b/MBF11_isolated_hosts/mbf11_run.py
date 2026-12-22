#!/usr/bin/env python3
"""MBF11: COPIED from ../MBF5_hosted_numerics/mbf5_run.py (not edited there). Changes: imports mbf11_core; wall cap
default 5400 s; writes runs/ in this folder; the series also records the charge's inertial z-momentum per fluid
(P_charge) and the baryons' (P_baryons = V, mass 1), a diagnostic for the momentum audit (DEPARTURES). MBF5's header follows.

MBF5: one time-dependent hosted run in scaled units (G = M = a0 = 1). Adapted from ../MBF3_nonlinear_time/mbf3_run.py
(copied and extended; MBF3's file is not edited).

Axis z. The body moves +z relative to the host charge at V(t) = V0 + a_body t (V0 = W, scaled w_rel). In the body frame
the host charge streams at -V(t). The host field: grad phi_host = -a_field z-hat, i.e. the baryons fall at +a_field.
  --effect i     stream on (V0 = W), body held on a straight line (a_body = 0), field in the hold and Poisson solves
  --effect ii    no stream at t = 0 (V0 = 0), body falls freely (a_body = a_field)
  --effect both  stream on and falling
  --effect hc2   stream off, field on, body held at rest (a_body = 0, V0 = 0)    (control H-C2)
  --effect hc1   host off: no field, V0 = W, rho = cosmic charge                 (control H-C1)
  --sign +1: a_field along +z (body plunging toward the host, accelerating along its motion); -1: against it.
  --reading MS (two streams), SS (one clock, HJ viscosity), SSm (one clock, sticky charge; bracket)
  --start efe | iso
Writes runs/<tag>.json (and runs/<tag>_MUTATE<k>.json under MBF5_MUTATE=k).
"""
import argparse
import json
import math
import os
import resource
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mbf11_core as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = {"lo": (0.08, 32), "hi": (0.053, 48), "xlo": (0.12, 24)}


def tag_of(a):
    t = (f"{a.name}_{a.footing}_{a.effect}_{a.reading}_{a.start}_s{a.sign:+d}_xe{a.xe:.4g}_W{a.W:.4g}_{a.res}"
         f"_rout{a.rout:g}")
    if a.muK:
        t += f"_muK{a.muK:g}"
    if a.amode != "fixed":
        t += "_" + a.amode
    if getattr(a, "core", "reflect") != "reflect":
        t += "_core" + a.core
    if a.tagx:
        t += "_" + a.tagx
    return t.replace("+", "p")


def run(a):
    t0 = time.time()
    dlnr, nt = RES[a.res]
    grid = C.Grid(a.rin, a.rout, dlnr, nt)
    body = C.PointBody(1.0) if a.kind == "point" else C.PlummerBody(1.0, a.plummer_a)
    eff = a.effect
    a_field = 0.0 if eff == "hc1" else a.sign * a.xe           # baryons fall along +z at a_field
    model = C.Model(grid, body, muK=a.muK, g_ext=-a_field)      # grad phi_host = -a_field z-hat
    held_efe = model.static_held()
    u_out = model.outer_value()
    held0 = held_efe if a.start == "efe" else model.static_held(isolated=True)
    if eff == "hc1":
        held0 = held_efe
    a_body = a_field if eff in ("ii", "both") else 0.0
    V0 = a.W if eff in ("i", "both", "hc1") else 0.0
    rho_u = a.rhoG
    psi = held_efe["psi"]
    g_ext_r = model.g_ext * grid.ct * np.ones((grid.nr, 1))
    gst_efe = C.radial_g(grid, psi, u_out) - g_ext_r
    # isolated reference: the spherical law (exact for the point mass; Plummer: law of the enclosed mass)
    Rg = [r for r in a.rgr if grid.rf[0] * 1.05 < r < grid.rf[-1]]
    Rfine = [float(x) for x in np.geomspace(grid.rf[0] * 1.15, min(200.0, grid.rf[-1] / 3), 70)]
    Rall = sorted(set(Rg + Rfine))
    gst_s = C.sample(grid, gst_efe, Rall)
    gN = {r: float(body.gN(r)) for r in Rall}
    giso = {r: float(C.law_g(gN[r], 1.0)) for r in Rall}
    zeros = np.zeros((grid.nr, grid.nt))
    fluids = []
    M_in = held0["M_in0"]
    m0 = held0["m_held"].copy()
    if a.reading == "MS":
        fl = C.Fluid(grid, m0, zeros.copy(), zeros.copy(), 0.0, 0.0)
        fl.inner_reflect = True
        fluids.append(fl)
        fluids.append(C.Fluid(grid, rho_u + zeros, -V0 + zeros, zeros.copy(), rho_u, -V0))
    else:
        r = grid.rc[:, None] * np.ones((1, grid.nt))
        wts = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0
        avg_abs = (np.abs(m0) * wts[None, :]).sum(axis=1)
        below = np.nonzero(avg_abs < max(rho_u, 1e-300))[0]
        r_eq = float(grid.rc[below[0]]) if len(below) else float(grid.rf[-1])
        if a.req_override:
            r_eq = a.req_override
        if V0 != 0.0:
            S = r * r / (r * r + r_eq * r_eq)
            Sp = 2 * r * r_eq * r_eq / (r * r + r_eq * r_eq) ** 2
            vr = -V0 * grid.ct * (S + r * Sp)
            vt = V0 * S * grid.st
            vz = vr * grid.ct - vt * grid.st
            vR = vr * grid.st + vt * grid.ct
        else:
            vz, vR = zeros.copy(), zeros.copy()
        fl = C.Fluid(grid, rho_u + m0, vz, vR, rho_u, -V0)
        fl.momentum = a.reading == "SSm"
        fl.inner_reflect = a.core == "reflect"
        fluids.append(fl)
    r_eq_used = locals().get("r_eq", None)
    model.hold_tol = 1e-11
    omega = held0["omega_max"]
    dtf = a.dtf if a.dtf else min(0.5 / max(omega, 1e-30), a.dtf_cap)

    def drho():
        tot = sum(f.rho for f in fluids)
        return tot - rho_u, tot

    d, tot = drho()
    t = 0.0
    V = V0
    abody = a_body
    if a.amode == "self" and eff in ("ii", "both"):
        abody = a_field + C.self_pull_z(grid, d)
    model.a_body = abody
    breakdown = None
    try:
        Xi, phi, rnx, itx = model.fields(d, M_in, held0["psi"].copy(), held0["psi"].copy())
    except RuntimeError as exc:
        out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, start_failed=str(exc),
                   static=dict(M_in0=held0["M_in0"]), runtime_s=time.time() - t0)
        os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
        suf = "" if C.MUTATE_MODE == "0" else "_MUTATE" + C.MUTATE_MODE
        json.dump(out, open(os.path.join(HERE, "runs", out["tag"] + suf + ".json"), "w"), indent=1)
        print(out["tag"], "START FAILED:", exc)
        return out
    Fz, FR = model.force(Xi, phi, tot)

    def pull_b(dd, ph):
        """mean acceleration (+z) of the baryons: -d_z phi weighted by the grid baryons, plus the core baryons at the
        origin pulled by the charge dd (selfb: back-reaction on the baryons' centre of mass, minus its t = 0 value)."""
        fr_, ft_ = grid.cell_grad(ph, model.outer_value())
        az = -(fr_ * grid.ct - ft_ * grid.st)
        mg = float((model.rho_b * grid.V).sum())
        return (float((model.rho_b * grid.V * az).sum()) + model.Mb_in * C.self_pull_z(grid, dd)) / (mg + model.Mb_in)

    P0 = pull_b(d, phi) if a.amode == "selfb" else 0.0
    series = []
    thr = max(0.25 * abs(V0), 0.25 * a.xe)
    first_cross = None
    step, nfield = 0, 0
    passed = 0.0
    t_next_field = dtf
    t_next_out = 0.0
    max_res = rnx

    def measure():
        gnow = C.radial_g(grid, phi, u_out) - g_ext_r
        gs = C.sample(grid, gnow, Rall)
        fe, fi = {}, {}
        for r in Rall:
            fe[r] = {k: (gs[r][k] - gN[r]) / (gst_s[r][k] - gN[r]) for k in ("up", "down", "across", "avg")}
            fi[r] = {k: (gs[r][k] - gN[r]) / (giso[r] - gN[r]) for k in ("up", "down", "across", "avg")}
        return fe, fi

    def r_s_of(fe):
        """smallest fine radius beyond which the direction-averaged f_EFE stays < 0.5 (None if never)."""
        rs = None
        for r in reversed(Rfine):
            if fe[r]["avg"] < 0.5:
                rs = r
            else:
                break
        return rs

    while True:
        if t >= t_next_out - 1e-12:
            fe, fi = measure()
            ncross = 0
            hits = []
            for f in fluids:
                h, n = f.crossing(thr)
                hits += h
                ncross += n
            if ncross and first_cross is None:
                first_cross = dict(t=t, where=hits[:2])
            m_own = float((fluids[0].rho * grid.V).sum()) if a.reading == "MS" else None
            # MBF11 diagnostic (no physics change): inertial z-momentum of the charge in the box, per fluid, for the
            # momentum audit d/dt [M_b V + P_charge] = M_b a_field (U1 T3); the baryons' mass is 1 in scaled units
            p_ch = [float((f.rho * (f.vz + V) * grid.V).sum()) for f in fluids]
            series.append(dict(t=round(t, 6), f_efe={str(r): fe[r] for r in Rg}, f_iso={str(r): fi[r] for r in Rg},
                               r_s=r_s_of(fe), M_in=M_in, passed=passed, V=V, a_body=abody, ncross=ncross, hold_res=rnx, hold_it=itx,
                               own_charge_in_box=m_own, P_charge=p_ch, P_baryons=V * 1.0))
            t_next_out += a.dtout
            if t >= a.tend - 1e-12:
                break
        if time.time() - t0 > a.wallcap:
            breakdown = dict(t=t, error=f"wall-time cap {a.wallcap:.0f} s reached")
            break
        rate = max([f.max_rate() for f in fluids] + [1e-30])
        fmag = float(np.max(np.hypot(Fz, FR)))
        hmin = float(np.min(np.minimum(grid.hmin_r, grid.hmin_t)))
        dt = a.cfl / rate
        if fmag > 0:
            dt = min(dt, a.cfl * math.sqrt(hmin / fmag))
        dt = min(dt, t_next_field - t, t_next_out - t, a.tend - t)
        dt = max(dt, 1e-12)
        for f in fluids:
            absorbed = f.step(dt, Fz, FR)
            if a.core == "pass" and f is fluids[0] and a.reading != "MS":
                passed += absorbed           # swept charge that reached the rigid core leaves downstream
            else:
                M_in += absorbed
        t += dt
        V += abody * dt
        for f in fluids:
            f.in_vz = -V
        step += 1
        if t >= t_next_field - 1e-12:
            d, tot = drho()
            try:
                Xi, phi, rnx, itx = model.fields(d, M_in, Xi, phi)
            except RuntimeError as exc:
                fe, fi = measure()
                # diagnostics: monopole flux the enclosed charge needs (cap a0 = 1) and where the charge piles up
                shell = (d * grid.V).sum(axis=1)
                qenc = M_in + np.cumsum(shell)
                need = qenc / grid.rf[1:] ** 2
                imax = int(np.argmax(np.abs(d)))
                breakdown = dict(t=t, error=f"hold/Poisson solve failed: {exc}",
                                 f_efe_last={str(r): fe[r] for r in Rg}, max_monopole_flux=float(need.max()),
                                 r_max_flux=float(grid.rf[1 + int(np.argmax(need))]), host_flux=a.xe / (1 + a.xe),
                                 max_abs_density=float(np.abs(d).max()),
                                 r_max_density=float(grid.rc[imax // grid.nt]),
                                 theta_max_density=float(grid.tc[imax % grid.nt]))
                break
            if a.amode == "self" and eff in ("ii", "both"):
                abody = a_field + C.self_pull_z(grid, d)
                model.a_body = abody
            if a.amode == "selfb" and eff in ("ii", "both"):
                abody = a_field + pull_b(d, phi) - P0
                model.a_body = abody
            max_res = max(max_res, rnx)
            Fz, FR = model.force(Xi, phi, tot)
            nfield += 1
            t_next_field = t + dtf
            if not np.isfinite(Xi).all():
                breakdown = dict(t=t, error="non-finite Xi")
                break
    last = series[-1]
    # t_f: first output time after which the direction-averaged f_EFE stays within 0.02 of its last value (graded r)
    t_f = {}
    for r in Rg:
        key = str(r)
        fin = last["f_efe"][key]["avg"]
        tf = last["t"]
        for s_ in reversed(series):
            if abs(s_["f_efe"][key]["avg"] - fin) > 0.02:
                break
            tf = s_["t"]
        t_f[key] = tf
    lag = 0.2 * last["t"]
    prev = min(series, key=lambda s_: abs(s_["t"] - (last["t"] - lag)))
    dfmax = max(abs(last["f_efe"][str(r)][k] - prev["f_efe"][str(r)][k]) for r in Rg for k in ("avg",)) if Rg else 0
    fe_fin, fi_fin = measure() if breakdown is None else (None, None)
    out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, rho_unif=rho_u, selfb_P0=P0,
               grid=dict(nr=grid.nr, nt=grid.nt, r_in=grid.rf[0], r_out=grid.rf[-1]),
               static=dict(aq_res=held_efe["aq_res"], aq_it=held_efe["aq_it"], M_in0=held0["M_in0"],
                           g_static_efe={str(r): gst_s[r] for r in Rg}, gN={str(r): gN[r] for r in Rg},
                           g_iso={str(r): giso[r] for r in Rg},
                           extra_over_newton_efe_avg={str(r): gst_s[r]["avg"] / gN[r] - 1 for r in Rall},
                           held_charge_efe=float((held_efe["m_held"] * grid.V).sum()),
                           held_charge_start=float((m0 * grid.V).sum()), min_held_density=float(m0.min()),
                           max_held_density=float(m0.max())),
               omega_max=omega, dtf=dtf, r_eq=r_eq_used, first_crossing=first_cross, steps=step,
               field_solves=nfield, max_hold_residual=max_res, df_last=dfmax, settled=bool(dfmax < 0.02),
               t_f=t_f, series=series, final=last, breakdown=breakdown,
               fine_final=None if fe_fin is None else {str(r): dict(f_efe=fe_fin[r], f_iso=fi_fin[r]) for r in Rfine},
               runtime_s=time.time() - t0, maxrss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
    suf = "" if C.MUTATE_MODE == "0" else "_MUTATE" + C.MUTATE_MODE
    with open(os.path.join(HERE, "runs", out["tag"] + suf + ".json"), "w") as fh:
        json.dump(out, fh, indent=0)
    return out


def parser():
    p = argparse.ArgumentParser()
    p.add_argument("--name", default="test")
    p.add_argument("--footing", default="canonical")
    p.add_argument("--kind", default="point", choices=["point", "plummer"])
    p.add_argument("--plummer_a", type=float, default=1.0)
    p.add_argument("--xe", type=float, default=0.0)
    p.add_argument("--W", type=float, default=0.0)
    p.add_argument("--rhoG", type=float, default=0.0)
    p.add_argument("--effect", default="ii", choices=["i", "ii", "both", "hc2", "hc1"])
    p.add_argument("--sign", type=int, default=1)
    p.add_argument("--reading", default="MS", choices=["MS", "SS", "SSm"])
    p.add_argument("--start", default="efe", choices=["efe", "iso"])
    p.add_argument("--res", default="lo")
    p.add_argument("--rin", type=float, default=0.15)
    p.add_argument("--rout", type=float, default=2000.0)
    p.add_argument("--rgr", type=float, nargs="*", default=[0.5, 1.0, 2.0, 3.0])
    p.add_argument("--tend", type=float, default=30.0)
    p.add_argument("--dtout", type=float, default=1.0)
    p.add_argument("--dtf", type=float, default=0.0)
    p.add_argument("--dtf_cap", type=float, default=0.05)
    p.add_argument("--cfl", type=float, default=0.4)
    p.add_argument("--muK", type=float, default=0.0)
    p.add_argument("--amode", default="fixed", choices=["fixed", "self", "selfb"])
    p.add_argument("--req_override", type=float, default=0.0)
    p.add_argument("--wallcap", type=float, default=5400.0)
    p.add_argument("--core", default="reflect", choices=["reflect", "absorb", "pass"])
    p.add_argument("--tagx", default="")
    return p


if __name__ == "__main__":
    a = parser().parse_args()
    o = run(a)
    if "series" in o:
        fin = o["final"]
        print(o["tag"], "steps", o["steps"], "fields", o["field_solves"], "runtime %.0f s" % o["runtime_s"],
              "rss %.2f GB" % o["maxrss_gb"], "settled", o["settled"], "breakdown", o["breakdown"])
        for r, d in fin["f_efe"].items():
            print("  r=%s f_EFE: up %.4f down %.4f across %.4f avg %.4f | f_iso avg %.4f | t_f %.3g" % (
                r, d["up"], d["down"], d["across"], d["avg"], fin["f_iso"][r]["avg"], o["t_f"][r]))
        print("  r_s", fin["r_s"])

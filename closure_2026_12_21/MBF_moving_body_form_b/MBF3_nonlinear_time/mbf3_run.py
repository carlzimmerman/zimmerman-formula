#!/usr/bin/env python3
"""MBF3: one time-dependent run.  Usage:
    python mbf3_run.py --M 1e11 --footing canonical --muK 0 --start held2 --w 230 --res lo [--rout 20000] [--tend 10]
starts: held2 = boosted held charge + ambient stream as a second stream (multi-stream reading)
        held1 = boosted held charge, ONE velocity field (single-stream; adhesion continuation after a crossing)
        unheld = no held charge, ambient stream at -w everywhere at t = 0
        heldnoamb = boosted held charge, no ambient at all (control C4)
Writes runs/<tag>.json (and runs/<tag>_MUTATE.json under MBF3_MUTATE=1); final fields to runs/<tag>.npz (untracked).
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
import mbf3_core as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = {"lo": (0.08, 32), "hi": (0.053, 48), "xlo": (0.12, 24)}


HELD_STARTS = ("held2", "held1", "held1m", "heldnoamb")


def default_rin(args):
    """held starts: excise the stiff Newtonian core (x = g/a0 > ~12, where the static extra pull is < 10 per cent of
    Newton and the frozen word does not grade); it is carried as a rigid held core. Unheld: 0.8 kpc."""
    if args.start in HELD_STARTS:
        return 3.5 * (args.M / 1e11) ** 0.5
    return 0.8 * (args.M / 1e11) ** 0.5 if args.M < 1e9 else 0.8


def build(args):
    if args.rin is None:
        args.rin = default_rin(args)
    dlnr, nt = RES[args.res]
    grid = C.Grid(args.rin, args.rout, dlnr, nt)
    body = C.PointBody(args.M) if args.body == "point" else C.PlummerBody(args.M, args.plummer_a)
    g_ext = args.gext_a0 * C.A0[args.footing]
    model = C.Model(grid, body, args.footing, args.muK, g_ext=g_ext, stiff=args.stiff)
    return grid, body, model


def tag_of(args):
    t = (f"{args.body}_M{args.M:.0e}_{args.footing}_muK{args.muK:g}_{args.start}_w{args.w:g}_{args.res}"
         f"_rout{args.rout:g}")
    if args.gext_a0:
        t += f"_gext{args.gext_a0:g}"
    if args.stiff:
        t += "_stiff"
    if args.rho_amb_x != 1.0:
        t += f"_amb{args.rho_amb_x:g}"
    if args.tagx:
        t += "_" + args.tagx
    return t.replace("+", "")


def run(args):
    t0 = time.time()
    grid, body, model = build(args)
    held = model.static_held()
    u_out = model.outer_value()
    if args.dtf is None:
        args.dtf = 0.002
        if args.start in HELD_STARTS:
            args.dtf = min(0.002, 0.5 / held["omega_max"])
    psi = held["psi"]
    # the uniform external field's own radial part is removed from g (it is a boundary term, the same in every run)
    g_ext_r = model.g_ext * grid.ct * np.ones((grid.nr, 1))
    gst = C.radial_g(grid, psi, u_out) - g_ext_r
    rho_bar = C.RHO_BAR * args.rho_amb_x
    w = args.w * C.KMS
    U = args.rgrade_unit
    Rg = [r for r in C.GRADED_R if grid.rf[0] < r * U < grid.rf[-1]]
    gst_s = {r: v for r, v in zip(Rg, C.sample(grid, gst, [r * U for r in Rg]).values())}
    gN = {r: float(body.gN(r * U)) for r in Rg}
    zeros = np.zeros((grid.nr, grid.nt))
    fluids = []
    M_in = 0.0
    if args.start in HELD_STARTS:
        M_in = held["M_in0"]
    if args.start == "held2":
        fluids.append(C.Fluid(grid, held["m_held"].copy(), zeros.copy(), zeros.copy(), 0.0, 0.0))
        fluids.append(C.Fluid(grid, rho_bar + zeros, -w + zeros, zeros.copy(), rho_bar, -w))
    elif args.start == "heldnoamb":
        fluids.append(C.Fluid(grid, held["m_held"].copy(), zeros.copy(), zeros.copy(), 0.0, 0.0))
        rho_bar = 0.0
    elif args.start in ("held1", "held1m"):
        r = grid.rc[:, None] * np.ones((1, grid.nt))
        wts = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0
        avg_held = (held["m_held"] * wts[None, :]).sum(axis=1)
        below = np.nonzero(avg_held < rho_bar)[0]
        r_eq = float(grid.rc[below[0]]) if len(below) else float(grid.rf[-1])
        if args.req_override:
            r_eq = args.req_override
        S = r * r / (r * r + r_eq * r_eq)
        Sp = 2 * r * r_eq * r_eq / (r * r + r_eq * r_eq) ** 2
        vr = -w * grid.ct * (S + r * Sp)
        vt = w * S * grid.st
        vz = vr * grid.ct - vt * grid.st
        vR = vr * grid.st + vt * grid.ct
        fluids.append(C.Fluid(grid, rho_bar + held["m_held"], vz, vR, rho_bar, -w))
        fluids[0].momentum = args.start == "held1m"
    elif args.start == "unheld":
        fluids.append(C.Fluid(grid, rho_bar + zeros, -w + zeros, zeros.copy(), rho_bar, -w))
    else:
        raise ValueError(args.start)
    r_eq_used = locals().get("r_eq", None)
    if args.start in HELD_STARTS:
        # the rigid held core neither absorbs nor emits the held stream (an absorbing core ratchets the stiff held
        # mode into it; see DEPARTURES); held2's ambient stream stays absorbing
        fluids[0].inner_reflect = True
    model.hold_tol = 1e-11

    def drho():
        tot = sum(f.rho for f in fluids)
        return tot - rho_bar, tot

    d, tot = drho()
    Xi0 = psi.copy() if args.start in HELD_STARTS else u_out[None, :] + 0.0 * psi
    Xi, phi, rnx, itx = model.fields(d, M_in, Xi0, psi.copy())
    Fz, FR = model.force(Xi, phi, tot)
    f0_force = float(np.max(np.hypot(Fz, FR)))
    thr = max(0.25 * w, 50 * C.KMS)
    series = []
    first_cross = None
    t, step, nfield = 0.0, 0, 0
    t_next_field = args.dtf
    t_next_out = 0.0
    max_res = rnx
    while True:
        if t >= t_next_out - 1e-12:
            gnow = C.radial_g(grid, phi, u_out) - g_ext_r
            gs = {r: v for r, v in zip(Rg, C.sample(grid, gnow, [r * U for r in Rg]).values())}
            fr = {}
            for r in Rg:
                fr[str(r)] = {k: (gs[r][k] - gN[r]) / (gst_s[r][k] - gN[r]) for k in ("up", "down", "across", "avg")}
            hits_all, ncross = [], 0
            for f in fluids:
                h, n = f.crossing(thr)
                hits_all += h
                ncross += n
            if ncross and first_cross is None:
                first_cross = dict(t=t, where=hits_all[:2])
            mx = float(np.max(np.abs(sum(f.rho for f in fluids))) / max(rho_bar, 1e-300)) if rho_bar > 0 else None
            # stripped front on the upstream axis: smallest r where the first stream moves at < -w/2
            r_strip = None
            if w > 0:
                fast = np.nonzero(fluids[0].vz[:, 0] < -0.5 * w)[0]
                r_strip = float(grid.rc[fast[0]]) if len(fast) else None
            series.append(dict(t=round(t, 6), f=fr, M_in=M_in, ncross=ncross, max_rho_over_bar=mx,
                               hold_res=rnx, hold_it=itx, r_strip_up=r_strip))
            t_next_out += args.dtout
            if t >= args.tend - 1e-12:
                break
        if time.time() - t0 > args.wallcap:
            series.append(dict(t=t, error=f"wall-time cap {args.wallcap:.0f} s reached"))
            break
        rate = max([f.max_rate() for f in fluids] + [1e-30])
        fmag = float(np.max(np.hypot(Fz, FR)))
        hmin = float(np.min(np.minimum(grid.hmin_r, grid.hmin_t)))
        dt = args.cfl / rate
        if fmag > 0:
            dt = min(dt, args.cfl * math.sqrt(hmin / fmag))
        dt = min(dt, t_next_field - t, t_next_out - t, args.tend - t)
        dt = max(dt, 1e-12)
        for f in fluids:
            M_in += f.step(dt, Fz, FR)
        t += dt
        step += 1
        if t >= t_next_field - 1e-12:
            d, tot = drho()
            try:
                Xi, phi, rnx, itx = model.fields(d, M_in, Xi, phi)
            except RuntimeError as exc:   # the hold equation has no solution (flux cap exceeded) or blew up
                gnow = C.radial_g(grid, phi, u_out) - g_ext_r
                gs = {r: v for r, v in zip(Rg, C.sample(grid, gnow, [r * U for r in Rg]).values())}
                f_last = {str(r): {k: (gs[r][k] - gN[r]) / (gst_s[r][k] - gN[r]) for k in ("up", "down", "across",
                                                                                         "avg")} for r in Rg}
                series.append(dict(t=t, error=f"hold/Poisson solve failed: {exc}", f_last_solved=f_last))
                break
            max_res = max(max_res, rnx)
            Fz, FR = model.force(Xi, phi, tot)
            nfield += 1
            t_next_field = t + args.dtf
            if not np.isfinite(Xi).all():
                series.append(dict(t=t, error="non-finite Xi"))
                break
    # steady: change of f over the last 2 Gyr (or the last 20 per cent of the run)
    lag = min(2.0, 0.2 * args.tend)
    breakdown = next((s_ for s_ in series if "error" in s_), None)
    series = [s_ for s_ in series if "error" not in s_]
    last = series[-1]
    prev = min(series, key=lambda s: abs(s["t"] - (last["t"] - lag)))
    dfmax = 0.0
    for r in Rg:
        for k in ("up", "down", "across", "avg"):
            dfmax = max(dfmax, abs(last["f"][str(r)][k] - prev["f"][str(r)][k]))
    out = dict(tag=tag_of(args), args=vars(args), mutate=C.MUTATE, rho_bar=rho_bar, a0=model.a0,
               grid=dict(nr=grid.nr, nt=grid.nt, r_in=grid.rf[0], r_out=grid.rf[-1]),
               static=dict(aq_res=held["aq_res"], aq_it=held["aq_it"], M_in0=held["M_in0"],
                           g_static={str(r): gst_s[r] for r in Rg}, gN={str(r): gN[r] for r in Rg},
                           law_g={str(r): float(C.law_g(gN[r], model.a0)) for r in Rg}, r_unit_kpc=U,
                           held_charge_inside_box=float((held["m_held"] * grid.V).sum())),
               initial_max_force=f0_force, omega_max=held["omega_max"], r_eq=r_eq_used, first_crossing=first_cross, steps=step, field_solves=nfield,
               max_hold_residual=max_res, df_last=dfmax, df_lag_gyr=lag, steady=bool(dfmax < 0.01 * lag and breakdown is None),
               series=series, final=series[-1], breakdown=breakdown,
               runtime_s=time.time() - t0,
               maxrss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
    suf = "_MUTATE" if C.MUTATE else ""
    with open(os.path.join(HERE, "runs", out["tag"] + suf + ".json"), "w") as fh:
        json.dump(out, fh, indent=1)
    if args.save_fields:
        np.savez_compressed(os.path.join(HERE, "runs", out["tag"] + suf + ".npz"), Xi=Xi, phi=phi, psi=psi,
                            rho=sum(f.rho for f in fluids), rc=grid.rc, tc=grid.tc)
    return out


def parser():
    p = argparse.ArgumentParser()
    p.add_argument("--M", type=float, default=1e11)
    p.add_argument("--body", default="point", choices=["point", "plummer"])
    p.add_argument("--plummer_a", type=float, default=3.0)
    p.add_argument("--footing", default="canonical")
    p.add_argument("--muK", type=float, default=0.0)
    p.add_argument("--start", default="held2")
    p.add_argument("--w", type=float, default=230.0)
    p.add_argument("--res", default="lo")
    p.add_argument("--rin", type=float, default=None)
    p.add_argument("--rout", type=float, default=20000.0)
    p.add_argument("--tend", type=float, default=10.0)
    p.add_argument("--dtf", type=float, default=None)
    p.add_argument("--dtout", type=float, default=0.5)
    p.add_argument("--cfl", type=float, default=0.4)
    p.add_argument("--gext_a0", type=float, default=0.0)
    p.add_argument("--stiff", action="store_true")
    p.add_argument("--rho_amb_x", type=float, default=1.0)
    p.add_argument("--save_fields", action="store_true")
    p.add_argument("--rgrade_unit", type=float, default=1.0)
    p.add_argument("--tagx", default="")
    p.add_argument("--req_override", type=float, default=0.0)
    p.add_argument("--wallcap", type=float, default=1500.0)
    return p


if __name__ == "__main__":
    a = parser().parse_args()
    o = run(a)
    fin = o["final"]
    print(o["tag"], "steps", o["steps"], "fields", o["field_solves"], "runtime %.0f s" % o["runtime_s"],
          "rss %.2f GB" % o["maxrss_gb"], "steady", o["steady"], "cross", o["first_crossing"])
    for r, d in fin["f"].items():
        print("  r=%s f: up %.4f down %.4f across %.4f avg %.4f" % (r, d["up"], d["down"], d["across"], d["avg"]))

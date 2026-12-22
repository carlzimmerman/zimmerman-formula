#!/usr/bin/env python3
"""MBF7: one time-dependent hosted run on a circular orbit, in the frame co-rotating with the orbit (scaled units
G = M = a0 = 1). Adapted from ../MBF5_hosted_numerics/mbf5_run.py (copied and extended; MBF5's file is not edited).

Frame (C2): origin at the body, x from the host to the body (polar axis of the grid), z along Omega, y the motion.
The host's field (uniform, along -x) enters the hold and Poisson solves through the outer boundary. Switches:
  --push 1     the uniform push g_ext x-hat on all charge (P)
  --Omega w    the frame's rate; --C 1 centrifugal gradient, --K 1 Coriolis
  --stream     off    : no host charge in the box (effect (ii) alone on the circle; C-C2, C-C3, boost scan)
               circ   : the host's standing charge, v_s = -W y-hat - Omega z x x (C2), density rho_G
               plunge : MBF5's plunge stream along the push, v_s = (W + x_e t) x-hat (rotation off; C-C1)
  --reading MS (own charge and host charge as two streams) | SS (one clock, HJ viscosity)
  --start_rot nonrot (graded: at rest in the body's non-rotating frame, v = -Omega z x x) | corot (v = 0)
Writes runs/<tag>.json (runs/<tag>_MUTATE<k>.json under MBF7_MUTATE=k).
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
import mbf7_core as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = {"lo": (0.08, 32), "hi": (0.053, 48), "xlo": (0.12, 24)}


def tag_of(a):
    t = (f"{a.name}_{a.footing}_{a.reading}_P{a.push}C{a.C}K{a.K}_Om{a.Omega:.4g}_st{a.stream}_xe{a.xe:.4g}"
         f"_W{a.W:.4g}_{a.res}_np{a.nphi}_rout{a.rout:g}")
    if a.core != "reflect":
        t += "_core" + a.core
    if a.start_rot != "nonrot":
        t += "_" + a.start_rot
    if a.push_mode != "analytic":
        t += "_pushpot"
    if a.carrier and a.carrier != ("cart" if a.nphi > 1 else "cyl"):
        t += "_" + a.carrier
    if a.hold_maxit != 25:
        t += f"_holdit{a.hold_maxit}"
    if a.retry:
        t += "_retry"
    if a.tagx:
        t += "_" + a.tagx
    return t.replace("+", "p")


def rnd(x, n=6):
    if isinstance(x, float):
        return float(f"{x:.{n}g}")
    if isinstance(x, dict):
        return {k: rnd(v, n) for k, v in x.items()}
    if isinstance(x, list):
        return [rnd(v, n) for v in x]
    return x


def run(a):
    t0 = time.time()
    dlnr, nt = RES[a.res]
    grid = C.Grid(a.rin, a.rout, dlnr, nt, a.nphi)
    body = C.PointBody(1.0) if a.kind == "point" else C.PlummerBody(1.0, a.plummer_a)
    model = C.Model(grid, body, muK=0.0, g_ext=a.xe)          # grad phi_host = +x_e x-hat: the host pulls toward -x
    held = model.static_held()
    u_out = model.outer_value()
    Om = a.Omega
    push = a.xe if a.push else 0.0
    if a.stream == "circ":
        U0, A = (0.0, -a.W, 0.0), (0.0, 0.0, 0.0)
    elif a.stream == "plunge":
        if Om != 0.0:
            raise SystemExit("the plunge stream is for rotation off only")
        U0, A = (a.W, 0.0, 0.0), (push, 0.0, 0.0)
    else:
        U0, A = (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
    push_pot = push if a.push_mode == "potential" else 0.0
    frame = C.Frame(grid, push=(0.0 if push_pot else push), Omega=Om, C=bool(a.C), K=bool(a.K), U0=U0, A=A, stream_rot=True)
    carrier = a.carrier if a.carrier else ("cart" if a.nphi > 1 else "cyl")
    frame.carrier = carrier
    Fl = C.FluidCart if carrier == "cart" else C.Fluid
    rho_u = a.rhoG if a.stream != "off" else 0.0
    gst = C.radial_g(grid, held["psi"], u_out) - a.xe * grid.ct
    Rg = [r for r in a.rgr if grid.rf[0] * 1.05 < r < grid.rf[-1]]
    Rfine = [float(x) for x in np.geomspace(grid.rf[0] * 1.15, min(200.0, grid.rf[-1] / 3), 70)]
    Rall = sorted(set(Rg + Rfine))
    samp = C.Sampler(grid, Rall)
    gst_s = samp(gst)
    gN = {r: float(body.gN(r)) for r in Rall}
    giso = {r: float(C.law_g(gN[r], 1.0)) for r in Rall}
    zeros = np.zeros((grid.nr, grid.nt, grid.nph))
    M_in = held["M_in0"]
    m0 = held["m_held"].copy()
    # own charge's start velocity
    if a.start_rot == "nonrot" and Om != 0.0:
        v0x, v0y, v0z = Om * grid.Y, -Om * grid.X, zeros
    else:
        v0x, v0y, v0z = zeros, zeros, zeros
    fluids = []
    r_eq = None
    if a.reading == "MS":
        vx, vw, vp = C.cart_to_cyl(grid, v0x, v0y, v0z)
        fl = Fl(grid, frame, m0, vx.copy(), vw.copy(), vp.copy(), 0.0)
        fl.inner_reflect = True
        fluids.append(fl)
        if a.stream != "off":
            sx, sy, sz = frame.stream_cart(grid.X, grid.Y, grid.Zc, 0.0)
            hx, hw, hp = C.cart_to_cyl(grid, sx, sy, sz)
            fluids.append(Fl(grid, frame, rho_u + zeros, hx, hw, hp, rho_u))
    else:
        if a.stream != "off" and a.W != 0.0:
            avg_abs = grid.dir_avg(np.abs(m0))
            below = np.nonzero(avg_abs < max(rho_u, 1e-300))[0]
            r_eq = float(grid.rc[below[0]]) if len(below) else float(grid.rf[-1])
            if a.req_override:
                r_eq = a.req_override
            r = grid.rc[:, None, None] * np.ones((1, grid.nt, grid.nph))
            S = r * r / (r * r + r_eq * r_eq)
            Sp = 2 * r * r_eq * r_eq / (r * r + r_eq * r_eq) ** 2
            # v = grad((U0 . x) S(r)) - Omega z x x
            U = np.array(U0)
            Ux = U[0] * grid.X + U[1] * grid.Y + U[2] * grid.Zc
            hx_, hy_, hz_ = grid.X / r, grid.Y / r, grid.Zc / r
            sx = U[0] * S + Ux * Sp * hx_ + v0x
            sy = U[1] * S + Ux * Sp * hy_ + v0y
            sz = U[2] * S + Ux * Sp * hz_ + v0z
        else:
            sx, sy, sz = v0x, v0y, v0z
        vx, vw, vp = C.cart_to_cyl(grid, sx, sy, sz)
        fl = Fl(grid, frame, rho_u + m0, vx.copy(), vw.copy(), vp.copy(), rho_u)
        fl.inner_reflect = a.core == "reflect"
        fluids.append(fl)
    model.hold_tol = 1e-11
    model.hold_maxit = a.hold_maxit
    model.hold.retry = bool(a.retry)
    omega = held["omega_max"]
    if a.dtf:
        dtf = a.dtf
    else:
        dtf = min(0.5 / max(omega, 1e-30), a.dtf_cap)
        if Om != 0.0:
            dtf = min(dtf, 0.02 / abs(Om))

    def drho():
        tot = sum(f.rho for f in fluids)
        return tot - rho_u

    d = drho()
    t = 0.0
    breakdown = None
    try:
        Xi, phi, rnx, itx = model.fields(d, M_in, held["psi"].copy(), held["psi"].copy())
    except RuntimeError as exc:
        out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, start_failed=str(exc),
                   static=dict(M_in0=held["M_in0"]), runtime_s=time.time() - t0)
        os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
        suf = "" if C.MUTATE_MODE == "0" else "_MUTATE" + C.MUTATE_MODE
        json.dump(out, open(os.path.join(HERE, "runs", out["tag"] + suf + ".json"), "w"))
        print(out["tag"], "START FAILED:", exc)
        return out
    Fb = model.force(Xi, phi, push_pot)
    Fx, Fw, Fp = frame.body_forces(*Fb)
    series = []
    step, nfield = 0, 0
    passed = 0.0
    t_next_field = dtf
    t_next_out = 0.0
    max_res = rnx
    stop_reason = "tend"
    tfw = a.tf_plunge if a.tf_plunge > 0 else 0.2 * a.tend

    def measure():
        gnow = C.radial_g(grid, phi, u_out) - a.xe * grid.ct
        gs = samp(gnow)
        fe, fi = {}, {}
        for r in Rall:
            fe[r] = {k: (gs[r][k] - gN[r]) / (gst_s[r][k] - gN[r]) for k in gs[r]}
            fi[r] = {k: (gs[r][k] - gN[r]) / (giso[r] - gN[r]) for k in ("avg",)}
        return fe, fi

    def r_s_of(fe):
        rs = None
        for r in reversed(Rfine):
            if fe[r]["avg"] < 0.5:
                rs = r
            else:
                break
        return rs

    def gone_settled():
        if not series or not Rg:
            return False
        last = series[-1]
        gone = all(last["f_efe"][str(r)]["avg"] < 0.05 for r in Rg)
        if not gone or last["t"] < tfw - 1e-9:
            return False
        prev = min(series, key=lambda s_: abs(s_["t"] - (last["t"] - tfw)))
        return all(abs(last["f_efe"][str(r)]["avg"] - prev["f_efe"][str(r)]["avg"]) <= 0.02 for r in Rg)

    while True:
        if t >= t_next_out - 1e-12:
            fe, fi = measure()
            m_own = float((fluids[0].rho * grid.V).sum()) if a.reading == "MS" else None
            series.append(dict(t=t, f_efe={str(r): fe[r] for r in Rg}, f_iso={str(r): fi[r] for r in Rg},
                               r_s=r_s_of(fe), M_in=M_in, passed=passed, hold_res=rnx, hold_it=itx,
                               own_charge_in_box=m_own, wall=time.time() - t0, steps=step))
            print("t %.4g steps %d fields %d wall %.0f f_avg %s" % (t, step, nfield, time.time() - t0, " ".join(
                "%.4f" % fe[r]["avg"] for r in Rg)), flush=True)
            t_next_out += a.dtout
            if t >= a.tend - 1e-12:
                break
            if a.autostop and gone_settled():
                stop_reason = "gone and settled"
                break
        if time.time() - t0 > a.wallcap:
            breakdown = dict(t=t, error=f"wall-time cap {a.wallcap:.0f} s reached")
            stop_reason = "wallcap"
            break
        rate = max([f.max_rate() for f in fluids] + [1e-30])
        fmag = float(np.max(np.sqrt(Fx ** 2 + Fw ** 2 + Fp ** 2)))
        hmin = float(np.min(np.minimum(grid.hmin_r, grid.hmin_t)))
        dt = a.cfl / rate
        if fmag > 0:
            dt = min(dt, a.cfl * math.sqrt(hmin / fmag))
        dt = min(dt, t_next_field - t, t_next_out - t, a.tend - t)
        dt = max(dt, 1e-12)
        for f in fluids:
            absorbed = f.step(dt, Fx, Fw, Fp, t)
            if a.core == "pass" and f is fluids[0] and a.reading != "MS":
                passed += absorbed
            else:
                M_in += absorbed
        t += dt
        step += 1
        if t >= t_next_field - 1e-12:
            d = drho()
            try:
                Xi, phi, rnx, itx = model.fields(d, M_in, Xi, phi)
            except RuntimeError as exc:
                fe, fi = measure()
                shell = (d * grid.V).sum(axis=(1, 2))
                qenc = M_in + np.cumsum(shell)
                need = qenc / grid.rf[1:] ** 2
                breakdown = dict(t=t, error=f"hold/Poisson solve failed: {exc}",
                                 f_efe_last={str(r): fe[r] for r in Rg}, max_monopole_flux=float(need.max()),
                                 r_max_flux=float(grid.rf[1 + int(np.argmax(need))]), host_flux=a.xe / (1 + a.xe))
                stop_reason = "hold solve lost"
                break
            max_res = max(max_res, rnx)
            Fb = model.force(Xi, phi, push_pot)
            Fx, Fw, Fp = frame.body_forces(*Fb)
            nfield += 1
            t_next_field = t + dtf
            if not np.isfinite(Xi).all():
                breakdown = dict(t=t, error="non-finite Xi")
                stop_reason = "non-finite"
                break
    last = series[-1]
    t_f5, t_fs, settled = {}, {}, {}
    for r in Rg:
        key = str(r)
        t5 = None
        for s_ in series:
            if s_["f_efe"][key]["avg"] < 0.5:
                t5 = s_["t"]
                break
        t_f5[key] = t5
        fin = last["f_efe"][key]["avg"]
        tf = last["t"]
        for s_ in reversed(series):
            if abs(s_["f_efe"][key]["avg"] - fin) > 0.02:
                break
            tf = s_["t"]
        t_fs[key] = tf
        if last["t"] >= tfw - 1e-9:
            prev = min(series, key=lambda s_: abs(s_["t"] - (last["t"] - tfw)))
            dfx = abs(fin - prev["f_efe"][key]["avg"])
        else:
            dfx = float("inf")
        settled[key] = dict(df_last_tf=dfx, settled=bool(dfx <= 0.02 or fin < 0.05))
    fe_fin, fi_fin = measure() if breakdown is None else (None, None)
    out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, rho_unif=rho_u, Omega=Om, push=push,
               grid=dict(nr=grid.nr, nt=grid.nt, nph=grid.nph, r_in=grid.rf[0], r_out=grid.rf[-1]),
               static=dict(aq_res=held["aq_res"], aq_res3d=held["aq_res3d"], aq_it=held["aq_it"],
                           M_in0=held["M_in0"], g_static_efe={str(r): gst_s[r] for r in Rg},
                           gN={str(r): gN[r] for r in Rg}, g_iso={str(r): giso[r] for r in Rg},
                           extra_over_newton_efe_avg={str(r): gst_s[r]["avg"] / gN[r] - 1 for r in Rg},
                           held_charge_efe=float((held["m_held"] * grid.V).sum())),
               omega_max=omega, dtf=dtf, r_eq=r_eq, steps=step, field_solves=nfield, max_hold_residual=max_res,
               stats=dict(C.STATS), tf_window=tfw, settled=settled, t_f_c5=t_f5, t_f_settle=t_fs,
               stop_reason=stop_reason, series=rnd(series), final=last, breakdown=breakdown,
               fine_final=None if fe_fin is None else rnd({str(r): dict(f_efe=fe_fin[r]["avg"], f_iso=fi_fin[r]["avg"])
                                                           for r in Rfine}),
               runtime_s=time.time() - t0, maxrss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
    suf = "" if C.MUTATE_MODE == "0" else "_MUTATE" + C.MUTATE_MODE
    with open(os.path.join(HERE, "runs", out["tag"] + suf + ".json"), "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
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
    p.add_argument("--Omega", type=float, default=0.0)
    p.add_argument("--push", type=int, default=1)
    p.add_argument("--C", type=int, default=1)
    p.add_argument("--K", type=int, default=1)
    p.add_argument("--stream", default="off", choices=["off", "circ", "plunge"])
    p.add_argument("--reading", default="MS", choices=["MS", "SS"])
    p.add_argument("--start_rot", default="nonrot", choices=["nonrot", "corot"])
    p.add_argument("--res", default="xlo")
    p.add_argument("--nphi", type=int, default=8)
    p.add_argument("--rin", type=float, default=0.3)
    p.add_argument("--rout", type=float, default=2000.0)
    p.add_argument("--rgr", type=float, nargs="*", default=[0.5, 1.0, 2.0])
    p.add_argument("--tend", type=float, default=30.0)
    p.add_argument("--dtout", type=float, default=1.0)
    p.add_argument("--dtf", type=float, default=0.0)
    p.add_argument("--dtf_cap", type=float, default=0.05)
    p.add_argument("--cfl", type=float, default=0.4)
    p.add_argument("--req_override", type=float, default=0.0)
    p.add_argument("--wallcap", type=float, default=5400.0)
    p.add_argument("--core", default="reflect", choices=["reflect", "pass"])
    p.add_argument("--tf_plunge", type=float, default=0.0)
    p.add_argument("--autostop", type=int, default=1)
    p.add_argument("--push_mode", default="analytic", choices=["analytic", "potential"])
    p.add_argument("--tagx", default="")
    p.add_argument("--carrier", default="", choices=["", "cart", "cyl"])
    p.add_argument("--hold_maxit", type=int, default=25)
    p.add_argument("--retry", type=int, default=0,
                   help="solver check: where the hold solve fails, retry with MBF5's plain Newton from the last step")
    return p


if __name__ == "__main__":
    a = parser().parse_args()
    o = run(a)
    if "series" in o:
        fin = o["final"]
        print(o["tag"], "steps", o["steps"], "fields", o["field_solves"], "runtime %.0f s" % o["runtime_s"],
              "rss %.2f GB" % o["maxrss_gb"], "stop", o["stop_reason"], "breakdown", o["breakdown"], "stats", o["stats"])
        for r, d in fin["f_efe"].items():
            print("  r=%s f_EFE: %s | f_iso avg %.4f | t_f(C5) %s | settled %s" % (
                r, " ".join("%s %.4f" % (k, v) for k, v in d.items()), fin["f_iso"][r]["avg"], o["t_f_c5"][r],
                o["settled"][r]))
        print("  r_s", fin["r_s"])

#!/usr/bin/env python3
"""SHK1 known answers (FROZEN_CRITERIA.md section 4). One part per call, each appends one JSON line to ka_parts.jsonl:
  python3 -I -B ka.py PART      PART in ka1 ka2 ka3a ka3bc_<row>_<cl> ka4 ka5 ka2d_<row>_<cl> ka2dhom
  python3 -I -B ka.py grade     -> ka.json / ka.out
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, time
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
import riemann as R

PARTS = os.path.join(HERE, "ka_parts.jsonl")
ROOT = S.ROOT
ROWS = {"b0.8": ("form", 0.8, 0.01559, 0.06771, 0.15528), "b0.4": ("form", 0.4, 0.00951, 0.04488, 0.11537),
        "m6": ("m6", 0.0, 0.225545, 0.22821, 0.33038)}           # kind, b, t_b (BL2D3), T_half (BL3), t_end
LADDER = (1e-3, 5e-4, 2.5e-4, 1.25e-4)


def emit(o):
    with open(PARTS, "a") as fh: fh.write(json.dumps(o) + "\n")
    print(json.dumps(o)[:1500], flush=True)


def l1(a, b, w):
    return float(np.sum(np.abs(a - b) * w))


def planar_riemann(E, cl, PL, uL, PR, uR, N, t=0.2):
    rf = np.linspace(-0.5, 0.5, N + 1)
    s = S.Solver(E, cl, "planar", rf)
    x = s.rc
    s.set_state(np.where(x < 0, PL, PR), np.where(x < 0, uL, uR))
    ok = s.advance_to(t)
    P, v, _ = s.prim()
    return x, P[:, 0], v[:, 0], ok


def errs(x, P, v, Pe, ve):
    dx = x[1] - x[0]
    eP = float(np.sum(np.abs(P - Pe)) / np.sum(np.abs(Pe)))
    ev = float(np.sum(np.abs(v - ve)) * dx / (max(np.max(np.abs(ve)), 1e-12) * 1.0))
    return eP, ev


# ------------------------------------------------------------------ KA1
def ka1():
    E = S.EOS("gamma14", exact=True)
    out = {}
    Ps_c, us_c = R.sod_closed()
    hs = R.hull_solve(E, 1.0, 0.0, 0.125, 0.0)
    out["hull_vs_closed"] = dict(dPi=abs(hs[2][0] - Ps_c), du=abs(hs[2][1] - us_c), closed=(Ps_c, us_c))
    for cl in ("A", "B"):
        if cl == "B":
            sol = R.lax_solve(E, "B", 1.0, 0.0, 0.125, 0.0); out["B_lax_ok"] = sol["lax_ok"]; out["B_star"] = (sol["Ps"], sol["us"])
        L = []
        for N in (400, 800, 1600, 3200):
            x, P, v, ok = planar_riemann(S.EOS("gamma14"), cl, 1.0, 0.0, 0.125, 0.0, N)
            if cl == "A": Pe, ve = R.sod_closed(x=x)
            else: Pe, ve = R.sample_lax(E, sol, x / 0.2)
            L.append((N,) + errs(x, P, v, Pe, ve))
        out[cl] = L
    emit(dict(part="ka1", **out))


# ------------------------------------------------------------------ KA2
def ka2():
    E = S.EOS("form", 0.8, exact=True); Et = S.EOS("form", 0.8)
    out = {}
    for nm, (PL, uL, PR, uR) in {"R1": (0.78, 0.0, 0.36, 0.0), "R2": (0.45, 0.3, 0.45, -0.3)}.items():
        sol = R.hull_solve(E, PL, uL, PR, uR)
        info = sol[5]; info["band_end_state"] = bool(0.540 <= info["Pi_star"] / 0.8 <= 0.908)
        resA, resB = [], []
        for N in (400, 800, 1600, 3200):
            x, P, v, ok = planar_riemann(Et, "A", PL, uL, PR, uR, N)
            Pe, ve, mono = R.sample_hull(sol, x / 0.2)
            resA.append((N,) + errs(x, P, v, Pe, ve))
            xb, Pb, vb, okb = planar_riemann(Et, "B", PL, uL, PR, uR, N)
            resB.append((N,) + errs(xb, Pb, vb, Pe, ve))      # information: B against A's exact
        info["monotone_speeds"] = mono
        # B Lax attempt: is every B wave genuinely nonlinear over its range?
        try:
            lb = R.lax_solve(E, "B", PL, uL, PR, uR)
            rng = [(min(PL, lb["Ps"]), max(PL, lb["Ps"])), (min(PR, lb["Ps"]), max(PR, lb["Ps"]))]
            gnl = [bool(np.all(E.gnl(np.linspace(a, b, 2001)) > 0)) for a, b in rng]
            info["B_lax"] = dict(Ps=lb["Ps"], us=lb["us"], lax_ok=lb["lax_ok"], gnl_ranges=gnl,
                                 constructed=bool(all(gnl) and lb["lax_ok"]))
        except Exception as e:
            info["B_lax"] = dict(constructed=False, err=str(e))
        out[nm] = dict(info=info, A=resA, B_vs_Aexact_info=resB)
    # graded B problems (genuinely nonlinear)
    for nm, kind, b, (PL, uL, PR, uR) in (("R3", "m6", 0.0, (0.9, 0.0, 0.5, 0.0)),
                                           ("R4", "form", 0.8, (1.2, 0.1, 0.85, -0.1))):
        Ee = S.EOS(kind, b, exact=True); Ef = S.EOS(kind, b)
        o = {}
        for cl in ("A", "B"):
            sol = R.lax_solve(Ee, cl, PL, uL, PR, uR)
            rng = [(min(PL, sol["Ps"]), max(PL, sol["Ps"])), (min(PR, sol["Ps"]), max(PR, sol["Ps"]))]
            gnl = [bool(np.all(Ee.gnl(np.linspace(a, bb, 2001)) > 0)) for a, bb in rng]
            res = []
            for N in (400, 800, 1600, 3200):
                x, P, v, ok = planar_riemann(Ef, cl, PL, uL, PR, uR, N)
                Pe, ve = R.sample_lax(Ee, sol, x / 0.2)
                res.append((N,) + errs(x, P, v, Pe, ve))
            o[cl] = dict(lax_ok=sol["lax_ok"], gnl=gnl, star=(sol["Ps"], sol["us"]), W=sol["W"], err=res)
            if cl == "A":
                hs = R.hull_solve(Ee, PL, uL, PR, uR); o["hull_vs_lax_A"] = abs(hs[2][0] - sol["Ps"])
        out[nm] = o
    emit(dict(part="ka2", **out))


# ------------------------------------------------------------------ KA3 (a) BL3's Lagrangian scheme, own implementation
def bl3_lag(kind, b, N, d=3, t_stop=None, want_D=True, want_Th=True, snap_at=None):
    E = S.EOS(kind, b, exact=True)
    r_lo, r_hi = 0.25, 3.25
    an = np.linspace(r_lo, r_hi, N + 1); am = 0.5 * (an[1:] + an[:-1]); da = an[1] - an[0]
    area0 = (an[1:] ** d - an[:-1] ** d) / d
    P0 = np.tanh(2.5 * (am - 1)) + 0.1 * np.sin(2 * (am - 1))
    m = P0 * area0; on = m > 0
    X = an.copy(); V = S.v0f(an)

    def acc(X):
        area = (X[1:] ** d - X[:-1] ** d) / d
        Pc = np.where(on, m / np.where(area > 0, area, np.inf), 0.0)
        h = np.where(on, E.h(np.maximum(Pc, 0.0)), 0.0)
        a_ = np.zeros_like(X); a_[1:-1] = -(h[1:] - h[:-1]) / (0.5 * (X[2:] - X[:-2]))
        return a_
    t_meas = 0.01
    dt = 0.1 * da; nmeas = int(round(t_meas / dt)); dt_m = t_meas / nmeas
    i0 = int(round((1.0 - r_lo) / da))
    near = np.abs(am - 1.0) < 0.5
    tcur, step, D, Th = 0.0, 0, None, None
    snap = None
    while True:
        hs = dt_m if step < nmeas else dt
        if snap_at is not None and snap is None and tcur + hs > snap_at - 1e-15:
            hs = snap_at - tcur
        k1x, k1v = V, acc(X)
        k2x, k2v = V + 0.5 * hs * k1v, acc(X + 0.5 * hs * k1x)
        k3x, k3v = V + 0.5 * hs * k2v, acc(X + 0.5 * hs * k2x)
        k4x, k4v = V + hs * k3v, acc(X + hs * k3x)
        X = X + hs / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); V = V + hs / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        tcur += hs; step += 1
        if snap_at is not None and snap is None and abs(tcur - snap_at) < 1e-13:
            area = (X[1:] ** d - X[:-1] ** d) / d
            snap = (X.copy(), V.copy(), np.where(on, m / area, 0.0), on)
            return snap
        if step == nmeas and want_D:
            Rr, L = slice(i0, i0 + 5), slice(i0 - 4, i0 + 1)
            D = float(np.polyfit(X[Rr], V[Rr], 1)[0] - np.polyfit(X[L], V[L], 1)[0])
            if not want_Th: return D, None
        J = ((X[1:] ** d - X[:-1] ** d) / d) / area0
        if want_Th and Th is None and np.any(J[near] <= 0.5): Th = tcur
        if (Th is not None or not want_Th) and (D is not None or not want_D): return D, Th
        if tcur > 2.0: return D, Th


def ka3a():
    bl = json.load(open(os.path.join(ROOT, "closure_2026_11_06", "BL3_blend_3d", "bl3.json")))["grades"]
    out = {}
    for row, key in (("b0.8", "form_v3s_b0.8"), ("b0.4", "form_v3s_b0.4"), ("m6", "count_m6")):
        kind, b = ROWS[row][:2]
        res = []
        for k, N in enumerate((800, 1600)):
            D, Th = bl3_lag(kind, b, N)
            res.append(dict(N=N, D=D, D_bl3=bl[key]["D"][k], relD=abs(D - bl[key]["D"][k]) / abs(bl[key]["D"][k]),
                            Th=Th, Th_bl3=bl[key]["Th"][k], dTh=abs(Th - bl[key]["Th"][k])))
        out[row] = res
    emit(dict(part="ka3a", **out))


# ------------------------------------------------------------------ 1-D spherical setup used by KA3 / KA5 / graded
def sph_solver(kind, b, cl, dr, r_lo=0.6, r_hi=2.6, eos=None):
    N = int(round((r_hi - r_lo) / dr))
    rf = np.linspace(r_lo, r_hi, N + 1)
    s = S.Solver(eos or S.EOS(kind, b), cl, "sph", rf)
    a = s.rc
    s.set_state(S.Pi0f(a), S.v0f(a))
    return s


def maxcomp_grad(s, rmax=1.6):
    P, v, _ = s.prim(); P = P[:, 0]; v = v[:, 0]
    on = (P > 1e-6 * P.max()) & (s.rc <= rmax)
    g = -np.gradient(v, s.rc)
    return float(np.max(g[on]))


def ka3bc(row, cl):
    kind, b, tb, Th, tend = ROWS[row]
    t1, t2 = 0.9 * tb, 1.25 * tb
    X, V, Pc, on = bl3_lag(kind, b, 12800, snap_at=t1)
    xm = 0.5 * (X[1:] + X[:-1])
    res = []
    for dr in LADDER:
        s = sph_solver(kind, b, cl, dr)
        s.advance_to(t1)
        P, v, _ = s.prim(); P = P[:, 0]; v = v[:, 0]
        rf_, _ = S.front_and_transitions(s.rc, P)
        sel = (s.rc >= rf_ + 0.01) & (s.rc <= 1.6)
        Pref = np.interp(s.rc[sel], xm[on], Pc[on]); vref = np.interp(s.rc[sel], X, V)
        w = s.rc[sel] ** 2
        eP = float(np.sum(np.abs(P[sel] - Pref) * w) / np.sum(Pref * w))
        ev = float(np.sum(np.abs(v[sel] - vref) * w) / np.sum(np.abs(vref) * w))
        G1 = maxcomp_grad(s)
        s.advance_to(t2)
        G2 = maxcomp_grad(s)
        res.append(dict(dr=dr, eP=eP, ev=ev, G_09=G1, G_125=G2))
    emit(dict(part=f"ka3bc_{row}_{cl}", row=row, cl=cl, t1=t1, t2=t2, res=res))


# ------------------------------------------------------------------ KA4 homologous
def hom_exact(Pc, H, r, t):
    return Pc * (1 + H * t) ** -3 + 0 * r, H * r / (1 + H * t)


def ka4():
    out = {}
    H = 0.5
    for kind, b, Pc in (("m6", 0.0, 0.9), ("form", 0.8, 0.7)):
        for cl in ("A", "B"):
            res = []
            for dr in (2e-3, 1e-3):
                N = int(round(2.0 / dr)); rf = np.linspace(1.0, 3.0, N + 1)
                rg_lo = np.array([1.0 - 1.5 * dr, 1.0 - 0.5 * dr]); rg_hi = np.array([3.0 + 0.5 * dr, 3.0 + 1.5 * dr])
                holder = {}
                bc = lambda t: (hom_exact(Pc, H, rg_lo, t), hom_exact(Pc, H, rg_hi, t))
                s = S.Solver(S.EOS(kind, b), cl, "sph", rf, bc_r=bc)
                P0, v0 = hom_exact(Pc, H, s.rc, 0.0); s.set_state(P0, v0)
                worst = -np.inf; nsh = 0
                for T in np.arange(0.1, 1.5001, 0.1):
                    s.advance_to(T)
                    P, v, _ = s.prim(); P = P[:, 0]; v = v[:, 0]
                    worst = max(worst, float(np.max(-np.gradient(v, s.rc))))
                    nsh += len(S.shocks(s.rc, v, P, 1.0, 3.0))
                Pe, ve = hom_exact(Pc, H, s.rc, s.t)
                err = max(float(np.max(np.abs(P - Pe) / Pe)), float(np.max(np.abs(v - ve) / np.abs(ve))))
                res.append(dict(dr=dr, max_neg_dvdr=worst, nshock=nsh, err=err, Q_end=float(Pe[0] / b) if b else None))
            out[f"{kind}_{cl}"] = res
    emit(dict(part="ka4", **out))


def ka2dhom():
    H, Pc, dr, nth = 0.5, 0.7, 2e-3, 32
    out = {}
    for cl in ("A", "B"):
        N = int(round(2.0 / dr)); rf = np.linspace(1.0, 3.0, N + 1)
        rg_lo = np.array([1.0 - 1.5 * dr, 1.0 - 0.5 * dr]); rg_hi = np.array([3.0 + 0.5 * dr, 3.0 + 1.5 * dr])
        bc = lambda t: (hom_exact(Pc, H, rg_lo, t), hom_exact(Pc, H, rg_hi, t))
        s = S.Solver(S.EOS("form", 0.8), cl, "axi", rf, nth=nth, bc_r=bc)
        P0, v0 = hom_exact(Pc, H, s.rc, 0.0)
        s.set_state(np.repeat(P0[:, None], nth, 1), np.repeat(v0[:, None], nth, 1))
        worst = -np.inf
        for T in np.arange(0.1, 1.5001, 0.1):
            s.advance_to(T)
            P, vr, vt = s.prim()
            worst = max(worst, float(np.max(-np.gradient(vr, s.rc, axis=0))))
        Pe, ve = hom_exact(Pc, H, s.rc, s.t)
        err = max(float(np.max(np.abs(P - Pe[:, None]) / Pe[:, None])), float(np.max(np.abs(vr - ve[:, None]) / ve[:, None])))
        out[cl] = dict(max_neg_dvdr=worst, err=err, max_vt=float(np.max(np.abs(vt))))
    emit(dict(part="ka2dhom", **out))


# ------------------------------------------------------------------ KA5
def ka5():
    out = {}
    E = S.EOS("form", 0.8)
    for cl in ("A", "B"):
        rf = np.linspace(0.0, 1.0, 801)
        s = S.Solver(E, cl, "planar", rf, bc_r="periodic")
        x = s.rc
        s.set_state(0.6 + 0.2 * np.sin(2 * np.pi * x), 0.1 * np.sin(2 * np.pi * x + 1))
        T0 = s.totals(); s.advance_to(0.5); T1 = s.totals()
        P, v, _ = s.prim()
        nsh = len(S.shocks(x, v[:, 0], P[:, 0], 0.0, 1.0))
        o = dict(charge=abs(T1["Q"] - T0["Q"]) / T0["Q"], nshock=nsh)
        if cl == "A": o["momentum"] = abs(T1["P"] - T0["P"]) / T0["Pabs"]
        else: o["bernoulli_int_v"] = abs(T1["W"] - T0["W"]) / T0["Wabs"]
        o["energy_change_info"] = (T1["E"] - T0["E"]) / T0["E"]
        out["planar_" + cl] = o
    for cl in ("A", "B"):
        s = sph_solver("m6", 0.0, cl, 1e-3)
        T0 = s.totals(); s.advance_to(ROWS["m6"][4], book=True); T1 = s.totals()
        o = dict(charge=abs(T1["Q"] + s.acc["Fq"] - T0["Q"]) / T0["Q"])
        if cl == "A": o["momentum_balance"] = abs(T1["P"] - T0["P"] + s.acc["Fm"] - s.acc["Sm"]) / T1["Pabs"]
        out["sph_" + cl] = o
    emit(dict(part="ka5", **out))


# ------------------------------------------------------------------ 2-D known answer: sphere = 1-D
def R2(row):
    kind, b, tb, Th, tend = ROWS[row]
    s = sph_solver(kind, b, "A", 1e-3)
    P, v, _ = s.prim(); s0 = float(np.max(np.abs(v) + s.E.c(P)))
    return 1.45 + 1.5 * tend * s0, s0


def ka2d(row, cl):
    kind, b, tb, Th, tend = ROWS[row]
    rhi, s0 = R2(row)
    dr = 1e-3; N = int(round((rhi - 0.6) / dr)); rhi = 0.6 + N * dr
    rf = np.linspace(0.6, rhi, N + 1)
    s1 = S.Solver(S.EOS(kind, b), cl, "sph", rf); s1.set_state(S.Pi0f(s1.rc), S.v0f(s1.rc))
    s2 = S.Solver(S.EOS(kind, b), cl, "axi", rf, nth=64)
    a = np.repeat(s2.rc[:, None], 64, 1); s2.set_state(S.Pi0f(a), S.v0f(a))
    t0 = time.time()
    while s1.t < tend - 1e-14:
        d1, d2 = s1.dt_cfl(), s2.dt_cfl()
        dt = min(d1, tend - s1.t)
        same_dt = d2 >= d1
        s1.step(dt); s2.step(dt)
    P1, v1, _ = s1.prim(); P2, v2, vt2 = s2.prim()
    o = dict(part=f"ka2d_{row}_{cl}", row=row, cl=cl, R2=rhi, s0=s0, N=N,
             dPi=float(np.max(np.abs(P2 - P1)) / P1.max()), dv=float(np.max(np.abs(v2 - v1)) / np.max(np.abs(v1))),
             vt=float(np.max(np.abs(vt2)) / np.max(np.abs(v1))), radial_dt_binds=bool(same_dt),
             wall=round(time.time() - t0, 1))
    emit(o)


def grade():
    parts = {}
    for ln in open(PARTS):
        if ln.strip():
            o = json.loads(ln); parts[o["part"]] = o
    lines, ok = [], {}
    pr = lines.append
    # KA1
    k = parts["ka1"]
    for cl in ("A", "B"):
        e = k[cl]; f, m = e[-1], e[-2]
        g = f[1] <= 5e-3 and f[2] <= 5e-3 and f[1] <= 0.8 * m[1] and f[2] <= 0.8 * m[2]
        ok[f"KA1_{cl}"] = bool(g); pr(f"KA1 Sod {cl}: L1 (N, ePi, ev) {[tuple(round(x, 6) for x in r) for r in e]} -> {'PASS' if g else 'FAIL'}")
    hv = k["hull_vs_closed"]; g = hv["dPi"] <= 1e-8 and hv["du"] <= 1e-8; ok["KA1_hull"] = bool(g)
    pr(f"KA1 hull solver vs closed form middle state: dPi {hv['dPi']:.2e} du {hv['du']:.2e} -> {'PASS' if g else 'FAIL'}; B Lax ok {k['B_lax_ok']}, B star {k['B_star']}, A star {hv['closed']}")
    # KA2
    k = parts["ka2"]; comp_any = False
    for nm in ("R1", "R2"):
        i = k[nm]["info"]; e = k[nm]["A"]; f, m = e[-1], e[-2]
        comp = any(w["composite"] for w in i["waves"].values()) and i["band_end_state"]
        comp_any |= comp
        g = f[1] <= 1e-2 and f[2] <= 1e-2 and f[1] <= 0.8 * m[1] and f[2] <= 0.8 * m[2] and i["monotone_speeds"]
        ok[f"KA2_{nm}_A"] = bool(g)
        pr(f"KA2 {nm} A (hull): star Pi {i['Pi_star']:.5f} (Pi/b {i['Pi_star'] / 0.8:.4f}, in band {i['band_end_state']}), u {i['u_star']:.5f}; waves {i['waves']}")
        pr(f"   A L1 {[tuple(round(x, 6) for x in r) for r in e]} -> {'PASS' if g else 'FAIL'}")
        pr(f"   B Lax attempt: {i['B_lax']}; B numerical vs A exact (information) {[tuple(round(x, 5) for x in r) for r in k[nm]['B_vs_Aexact_info']]}")
    ok["KA2_composite_present"] = bool(comp_any); pr(f"KA2 composite wave with an end state in the band: {comp_any}")
    for nm in ("R3", "R4"):
        for cl in ("A", "B"):
            o = k[nm][cl]; e = o["err"]; f, m = e[-1], e[-2]
            g = o["lax_ok"] and all(o["gnl"]) and f[1] <= 1e-2 and f[2] <= 1e-2 and f[1] <= 0.8 * m[1] and f[2] <= 0.8 * m[2]
            ok[f"KA2_{nm}_{cl}"] = bool(g)
            pr(f"KA2 {nm} {cl} (Lax): star {o['star']}, waves {o['W']}, lax {o['lax_ok']} gnl {o['gnl']}, L1 {[tuple(round(x, 6) for x in r) for r in e]} -> {'PASS' if g else 'FAIL'}")
        pr(f"   {nm} hull vs Lax (A) star Pi difference {k[nm]['hull_vs_lax_A']:.2e}")
    # KA3a
    k = parts["ka3a"]
    for row in ROWS:
        for r in k[row]:
            g = r["relD"] <= 1e-6 and r["dTh"] <= 1e-9; ok[f"KA3a_{row}_{r['N']}"] = bool(g)
            pr(f"KA3a {row} N {r['N']}: D {r['D']:.10e} vs BL3 {r['D_bl3']:.10e} (rel {r['relD']:.1e}); T_half {r['Th']:.9f} vs {r['Th_bl3']:.9f} -> {'PASS' if g else 'FAIL'}")
    # KA3b/c
    for row in ROWS:
        for cl in ("A", "B"):
            o = parts[f"ka3bc_{row}_{cl}"]; rs = o["res"]
            f, m = rs[-1], rs[-2]
            g = f["eP"] <= 2e-3 and f["ev"] <= 2e-3 and f["eP"] <= 0.7 * m["eP"] and f["ev"] <= 0.7 * m["ev"]
            ok[f"KA3b_{row}_{cl}"] = bool(g)
            r09, r125 = f["G_09"] / m["G_09"], f["G_125"] / m["G_125"]
            pr(f"KA3b {row} {cl} at 0.9 t_b = {o['t1']:.6f}: (dr, ePi, ev) {[(r['dr'], round(r['eP'], 7), round(r['ev'], 7)) for r in rs]} -> {'PASS' if g else 'FAIL'}")
            line = f"KA3c {row} {cl}: G ratio finest/previous at 0.9 t_b {r09:.3f}, at 1.25 t_b {r125:.3f}; G {[(round(r['G_09'], 3), round(r['G_125'], 3)) for r in rs]}"
            if row == "m6":
                g = r09 <= 1.15 and r125 >= 1.4; ok[f"KA3c_m6_{cl}"] = bool(g); line += f" -> {'PASS' if g else 'FAIL'}"
            else:
                line += " (information)"
            pr(line)
    # KA4
    k = parts["ka4"]
    for key in ("m6_A", "m6_B", "form_A", "form_B"):
        a, b_ = k[key]
        g = a["max_neg_dvdr"] < 0 and b_["max_neg_dvdr"] < 0 and a["nshock"] == 0 and b_["nshock"] == 0 and b_["err"] <= 1e-3 and b_["err"] < a["err"]
        ok[f"KA4_{key}"] = bool(g); pr(f"KA4 {key}: {k[key]} -> {'PASS' if g else 'FAIL'}")
    k = parts["ka2dhom"]
    for cl in ("A", "B"):
        g = k[cl]["max_neg_dvdr"] < 0 and k[cl]["err"] <= 1e-2
        ok[f"KA4_2d_{cl}"] = bool(g); pr(f"KA4 2-D {cl}: {k[cl]} -> {'PASS' if g else 'FAIL'} (line: no compression; error printed)")
    # KA5
    k = parts["ka5"]
    for cl in ("A", "B"):
        o = k["planar_" + cl]
        g = o["charge"] <= 1e-12 and (o.get("momentum", 0) <= 1e-12) and (o.get("bernoulli_int_v", 0) <= 1e-12)
        ok[f"KA5_planar_{cl}"] = bool(g); pr(f"KA5 planar {cl}: {o} -> {'PASS' if g else 'FAIL'}")
        o = k["sph_" + cl]
        g = o["charge"] <= 1e-12 and o.get("momentum_balance", 0) <= 1e-11
        ok[f"KA5_sph_{cl}"] = bool(g); pr(f"KA5 spherical {cl}: {o} -> {'PASS' if g else 'FAIL'}")
    one_d = all(v for kk, v in ok.items())
    ok2 = {}
    for row in ROWS:
        for cl in ("A", "B"):
            o = parts.get(f"ka2d_{row}_{cl}")
            if o is None: continue
            g = o["dPi"] <= 1e-9 and o["dv"] <= 1e-9 and o["vt"] <= 1e-12
            ok2[f"KA2D_{row}_{cl}"] = bool(g)
            pr(f"KA 2-D sphere = 1-D {row} {cl}: dPi {o['dPi']:.1e} dv {o['dv']:.1e} vt {o['vt']:.1e} (radial dt binds {o['radial_dt_binds']}, R2 {o['R2']:.3f}) -> {'PASS' if g else 'FAIL'}")
    word1 = "KNOWN ANSWERS HOLD (1-D)" if one_d else "NOT DECIDED (KNOWN ANSWER): " + ", ".join(k for k, v in ok.items() if not v)
    word2 = ("KNOWN ANSWERS HOLD (2-D)" if ok2 and all(ok2.values()) and ok["KA4_2d_A"] and ok["KA4_2d_B"]
             else "2-D NOT DECIDED (KNOWN ANSWER): " + ", ".join(k for k, v in ok2.items() if not v))
    pr(word1); pr(word2)
    json.dump(dict(checks=ok, checks2d=ok2, word1=word1, word2=word2), open(os.path.join(HERE, "ka.json"), "w"), indent=1)
    open(os.path.join(HERE, "ka.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    p = sys.argv[1]
    if p == "grade": grade()
    elif p.startswith("ka3bc_"): ka3bc(p.split("_")[1], p.split("_")[2])
    elif p.startswith("ka2d_"): ka2d(p.split("_")[1], p.split("_")[2])
    else: globals()[p]()

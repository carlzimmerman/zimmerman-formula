#!/usr/bin/env python3
"""FXG13 A5 (FROZEN_CRITERIA.md, committed alone first): A4's finite-mu runs with a shock-capturing carrier fluid.
Each accreted cold shell splits into a carrier fluid (fraction phi, barotropic Gamma = 2, P = (K/2m) rho_c^2; 1-D spherical
MUSCL-Hancock + HLL) and a collisionless rest (A4's shells, A4's integrator). Gas held; A4's history, core and targets.
    nice -n 15 python3 -I -B fxg13a5.py V                 validation V1 (dam break), V2 (n = 1 polytrope)  -> parts/valid.json
    nice -n 15 python3 -I -B fxg13a5.py RUN <foot> <phi>  one job (both cluster groups, mu = 3, 1, 0.3)    -> parts/run_<foot>_<phi>.json
    nice -n 15 python3 -I -B fxg13a5.py CTRL               K4 (phi = 0 vs A4), K5 (resolution), K1         -> parts/ctrl.json
    nice -n 15 python3 -I -B fxg13a5.py MUTATE             pressure off at mu = 1, phi = 1, median cluster  -> fxg13a5_MUTATE.json
    nice -n 15 python3 -I -B fxg13a5.py WORDS              words                                           -> fxg13a5.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
A4F = os.path.join(HERE, "..", "A4", "fxg13a4.py"); A4S = open(A4F).read()
MODE = sys.argv[1] if len(sys.argv) > 1 else "WORDS"
T0W = time.time(); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
def dump(path, obj): json.dump(obj, open(path, "w"), indent=1, default=float)

# ---------------------------------------------------------------- A4's constants, profiles and shell integrator (read-only text)
_pre = A4S[A4S.index('FEET = ("canonical"'):A4S.index('P(f"FXG13 A4')]
_prof = A4S[A4S.index("def mph"):A4S.index("# ---------------------------------------------------------------- the integrator")]
_int = A4S[A4S.index("NS = 1500"):A4S.index("def span")]
_k1 = A4S[A4S.index("def k1"):A4S.index("e1 = k1()")]
exec(_pre + _prof + _int + _k1)          # FEET, G, MPC, MSUN, GYR, A0, KK, RB, mph, prof, NS, Q0, ETA, NB, run (A4's), k1
RUN4 = run

def chain_profiles():
    OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
    OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
    ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
    DUMP = A4S[A4S.index('DUMP = r"""') + len('DUMP = r"""'):A4S.index('"""\nx = "sub(')]
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(DUMP) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    R = ONS["run"]("0.034", "fs", ONS["G5"] + x, ONS["SH"]); ST = R.get("ota1", [])
    k0 = {ft: R["footings"][ft]["mean"] for ft in FEET}
    PR = {}
    for ft in FEET:
        ks = sorted([c for c in ST if c["foot"] == ft and not c["xcop"]], key=lambda c: c["Mbt"])
        sel = [ks[min(len(ks) - 1, int(round(qq * (len(ks) - 1))))] for qq in (0.1, 0.3, 0.5, 0.7, 0.9)]
        PR[ft] = dict(kids=[prof(c) for c in sel], xcop=[prof(c) for c in ST if c["foot"] == ft and c["xcop"]])
    return PR, k0

# ---------------------------------------------------------------- the carrier fluid: 1-D MUSCL-Hancock + HLL, barotropic Gamma = 2
def geometry(edges, planar=False):
    if planar: A = np.ones_like(edges); V = np.diff(edges)
    else: A = 4 * math.pi * edges ** 2; V = 4 * math.pi / 3 * np.diff(edges ** 3)
    return dict(e=edges, c=0.5 * (edges[1:] + edges[:-1]) if planar else np.sqrt(edges[1:] * edges[:-1]), dx=np.diff(edges), A=A, V=V, planar=planar)

def minmod(a, b): return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)

def fluid_step(rho, mom, dt, geo, g, kom, floor):
    """one MUSCL-Hancock step; returns rho, mom, outer-face mass flux x dt (escaped). kom = K/m (P = kom rho^2 / 2, c^2 = kom rho)"""
    n = rho.size; u = mom / rho
    # ghosts: inner reflecting, outer outflow (u >= 0)
    R_ = np.concatenate([[rho[1], rho[0]], rho, [rho[-1], rho[-1]]]); U_ = np.concatenate([[-u[1], -u[0]], u, [max(u[-1], 0.0)] * 2])
    DX = np.concatenate([[geo["dx"][1], geo["dx"][0]], geo["dx"], [geo["dx"][-1]] * 2])
    G_ = np.concatenate([[-g[1], -g[0]], g, [g[-1]] * 2])
    RC = np.concatenate([[geo["c"][1], geo["c"][0]], geo["c"], [geo["c"][-1]] * 2])
    dr = np.zeros_like(R_); du = np.zeros_like(U_)
    dr[1:-1] = minmod(R_[1:-1] - R_[:-2], R_[2:] - R_[1:-1]); du[1:-1] = minmod(U_[1:-1] - U_[:-2], U_[2:] - U_[1:-1])
    geo_src = 0.0 if geo["planar"] else -2 * R_ * U_ / RC
    Rb = R_ - 0.5 * dt / DX * (U_ * dr + R_ * du) + 0.5 * dt * geo_src
    Ub = U_ - 0.5 * dt / DX * (U_ * du + kom * dr) + 0.5 * dt * G_
    # face i+1/2 between extended cells j = i+1 and j+1, for real faces 0..n (extended cells 1..n+2)
    rL = np.maximum(Rb[1:n + 2] + 0.5 * dr[1:n + 2], floor); uL = Ub[1:n + 2] + 0.5 * du[1:n + 2]
    rR = np.maximum(Rb[2:n + 3] - 0.5 * dr[2:n + 3], floor); uR = Ub[2:n + 3] - 0.5 * du[2:n + 3]
    cL = np.sqrt(kom * rL); cR = np.sqrt(kom * rR)
    SL = np.minimum(np.minimum(uL - cL, uR - cR), 0.0); SR = np.maximum(np.maximum(uL + cL, uR + cR), 0.0)
    FL = np.array([rL * uL, rL * uL ** 2 + 0.5 * kom * rL ** 2]); FR = np.array([rR * uR, rR * uR ** 2 + 0.5 * kom * rR ** 2])
    UL = np.array([rL, rL * uL]); UR = np.array([rR, rR * uR])
    den = np.where(SR - SL > 0, SR - SL, 1.0)
    F = np.where(SR - SL > 0, (SR * FL - SL * FR + SL * SR * (UR - UL)) / den, 0.5 * (FL + FR))
    F[0, 0] = 0.0                                              # reflecting inner face: no mass flux
    AF = geo["A"] * F; V = geo["V"]
    rn = rho - dt / V * (AF[0, 1:] - AF[0, :-1])
    Pc = 0.5 * kom * rho ** 2
    mn = mom - dt / V * (AF[1, 1:] - AF[1, :-1]) + (0.0 if geo["planar"] else dt * Pc * (geo["A"][1:] - geo["A"][:-1]) / V)
    mn = mn + dt * 0.5 * (rho + np.maximum(rn, floor)) * g
    added = np.sum(np.maximum(floor - rn, 0.0) * V); rn = np.maximum(rn, floor)
    return rn, mn, float(dt * AF[0, -1]), float(added)

# ---------------------------------------------------------------- V1: Gamma = 2 dam break (shallow water) against the exact Riemann solution
def dam_exact(x, t, hL=1.0, hR=0.5, gg=1.0, x0=0.5):
    def f(h, hk): return 2 * (math.sqrt(gg * h) - math.sqrt(gg * hk)) if h <= hk else (h - hk) * math.sqrt(0.5 * gg * (h + hk) / (h * hk))
    lo, hi = 1e-9, 10.0
    for _ in range(200):
        m = 0.5 * (lo + hi); (lo, hi) = (m, hi) if f(m, hL) + f(m, hR) < 0 else (lo, m)
    hs = 0.5 * (lo + hi); us = -f(hs, hL)                      # u* = u_L - f_L(h*), u_L = 0
    cL, cs = math.sqrt(gg * hL), math.sqrt(gg * hs)
    sh = hs * us / (hs - hR)                                   # right shock speed from the mass jump (u_R = 0)
    out = np.empty_like(x)
    for i, xx in enumerate(x):
        s = (xx - x0) / t
        if s <= -cL: out[i] = hL
        elif s <= us - cs: out[i] = ((2 * cL - s) / 3) ** 2 / gg   # inside the left rarefaction: c = (2 c_L - s) / 3
        elif s <= sh: out[i] = hs
        else: out[i] = hR
    return out, hs, us, sh

def v1():
    N = 400; e = np.linspace(0, 1, N + 1); geo = geometry(e, planar=True); x = geo["c"]
    rho = np.where(x < 0.5, 1.0, 0.5); mom = np.zeros(N); t = 0.0; T = 0.2; kom = 1.0
    while t < T - 1e-14:
        c = np.sqrt(kom * rho); dt = min(0.4 * np.min(geo["dx"] / (np.abs(mom / rho) + c)), T - t)
        rho, mom, _, _ = fluid_step(rho, mom, dt, geo, np.zeros(N), kom, 1e-12); t += dt
    ex, hs, us, sh = dam_exact(x, T); err = float(np.sum(np.abs(rho - ex)) / np.sum(ex))
    return dict(L1=err, h_star=hs, u_star=us, shock_speed=sh, ok=err <= 0.02)

def v2(mu=1.0, rhoc=1e13, N=384):
    """static n = 1 polytrope, self-gravity only: rho = rhoc sin(mu r)/(mu r) on r < pi/mu"""
    Rp = math.pi / mu; e = np.geomspace(0.005 * Rp, 2 * Rp, N + 1); geo = geometry(e); r = geo["c"]; V = geo["V"]
    kom = KK / mu ** 2; floor = 1e-12 * rhoc
    prof0 = np.where(r < Rp, rhoc * np.sin(mu * r) / (mu * r), 0.0); rho = np.maximum(prof0, floor); mom = np.zeros(N)
    Mc = 4 * math.pi / 3 * e[0] ** 3 * rhoc                   # unresolved centre: uniform sphere inside the first edge
    def grav(rho):
        Me = Mc + np.concatenate([[0.0], np.cumsum(rho * V)]); return -G * (Me[:-1] + 0.5 * rho * V) / r ** 2
    def rhalf(rho):
        Me = Mc + np.concatenate([[0.0], np.cumsum(rho * V)]); return float(np.interp(0.5 * Me[-1], Me, e))
    rh0 = rhalf(rho); cs = math.sqrt(kom * rhoc); T = 3 * Rp / cs; t = 0.0; n = 0
    while t < T:
        g = grav(rho); c = np.sqrt(kom * rho); u = mom / rho
        dt = min(0.4 * np.min(geo["dx"] / (np.abs(u) + c)), 0.4 * float(np.min(np.sqrt(geo["dx"] / np.maximum(np.abs(g), 1e-300)))), T - t)
        rho, mom, _, _ = fluid_step(rho, mom, dt, geo, g, kom, floor); t += dt; n += 1
    ins = r < Rp; err = float(np.sum(np.abs(rho - prof0)[ins] * V[ins]) / np.sum(prof0[ins] * V[ins])); dh = rhalf(rho) / rh0 - 1
    return dict(L1=err, rhalf_rel=dh, steps=n, crossing_times=3, ok=(err <= 0.03 and abs(dh) <= 0.02))

# ---------------------------------------------------------------- the combined run: A4's shells (weight 1 - phi once active) + the carrier fluid
def run5(p, mu, phi, NC=384, kom_override=None, nmax=2000000):
    """A4's integrator text, with the active shells' weight (1 - phi) dq and the carrier fluid on a log grid."""
    if phi == 0.0: return RUN4(p, None)
    rta, Ct = p["rta"], p["Ct"]; lr = np.log(p["r"])
    Mbf = lambda rr: np.where(rr >= p["r"][0], np.interp(np.log(np.maximum(rr, 1e-30)), lr, p["Mb"]), p["Mb"][0] * (rr / p["r"][0]) ** 3)
    Cr = lambda rr: np.where(rr >= p["r"][0], np.interp(np.log(np.maximum(rr, 1e-30)), lr, p["Nr"]), p["Nr"][0] * (rr / p["r"][0]) ** 3)
    corec = lambda rr: np.minimum(Cr(rr), Q0 * Ct)
    t0 = math.pi * math.sqrt(rta ** 3 / (8 * G * (p["Mbt"] + Ct)))
    q = Q0 + (np.arange(NS) + 0.5) * (1 - Q0) / NS; dq = (1 - Q0) * Ct / NS
    rq = rta * q ** (4 / 3); tq = t0 * q ** 1.5
    r = rq.copy(); v = np.zeros(NS); rfl = 0.01 * rta
    geo = geometry(np.geomspace(0.005 * rta, 3 * rta, NC + 1)); rc = geo["c"]; V = geo["V"]; E = geo["e"]
    kom = KK / mu ** 2 if kom_override is None else kom_override
    floor = 1e-12 * Ct / (4 * math.pi / 3 * rta ** 3); rho = np.full(NC, floor); mom = np.zeros(NC)
    floor_mass = float(np.sum(rho * V)); escaped = 0.0; deposited = 0.0
    cellq = np.clip(np.searchsorted(E, rq) - 1, 0, NC - 1)
    def masses(r, act):
        w = np.where(act, (1 - phi) * dq, dq); o = np.argsort(r); rs = r[o]; cw = np.cumsum(w[o])
        Mf_e = np.concatenate([[0.0], np.cumsum(rho * V)])
        return w, o, rs, cw, Mf_e
    def acc_shells(r, act, w, o, cw, Mf_e):
        re = np.maximum(r, rfl); cs = np.empty(NS); cs[o] = cw - 0.5 * w[o]
        Mf = np.interp(r, E, Mf_e, left=0.0, right=Mf_e[-1])
        Menc = Mbf(re) + corec(re) + cs + Mf; a = -G * Menc / re ** 2; a[~act] = 0.0; return a, Menc, re
    def g_fluid(rs, cw, Mf_e):
        k = np.searchsorted(rs, rc); Ms = np.where(k > 0, cw[np.maximum(k - 1, 0)], 0.0)
        Menc = Mbf(rc) + corec(rc) + Ms + Mf_e[:-1] + 0.5 * rho * V; return -G * Menc / rc ** 2
    t = float(tq.min()); act = tq <= t
    for i in np.where(act)[0]: rho[cellq[i]] += phi * dq / V[cellq[i]]; deposited += phi * dq
    w, o, rs, cw, Mf_e = masses(r, act); a, Menc, re = acc_shells(r, act, w, o, cw, Mf_e); n = 0; ok = True; why = None
    hist_t, hist_c = [], []
    def enclosed(R_):
        k = np.sum(r < R_); ww = np.where(act, (1 - phi) * dq, dq); Mf_e_ = np.concatenate([[0.0], np.cumsum(rho * V)])
        return (float(corec(np.array([R_]))[0]) + float(np.sum(ww[r < R_])) + float(np.interp(R_, E, Mf_e_)) - float(np.interp(R_, E, np.concatenate([[0.0], np.cumsum(np.full(NC, floor) * V)])))) / Ct
    while t < t0 and n < nmax:
        dt = ETA * float(np.min(np.minimum(np.sqrt(re[act] ** 3 / (G * Menc[act])), re[act] / np.maximum(np.abs(v[act]), 1e-30)))) if act.any() else t0
        gf = g_fluid(rs, cw, Mf_e); uf = mom / rho; cf = np.sqrt(kom * rho)
        dt = min(dt, 0.4 * float(np.min(geo["dx"] / (np.abs(uf) + cf + 1e-300))), 0.4 * float(np.min(np.sqrt(geo["dx"] / np.maximum(np.abs(gf), 1e-300)))))
        nxt = tq[tq > t]; dt = min(dt, t0 - t, (float(nxt.min()) - t) if nxt.size else dt)
        dt = max(dt, 1e-9 * t0)
        v[act] += 0.5 * dt * a[act]; r[act] += dt * v[act]
        neg = r < 0; r[neg] = -r[neg]; v[neg] = -v[neg]
        rho, mom, esc, add = fluid_step(rho, mom, dt, geo, gf, kom, floor); escaped += esc; floor_mass += add
        t += dt; newact = (tq <= t * (1 + 1e-12)) & ~act
        for i in np.where(newact)[0]: rho[cellq[i]] += phi * dq / V[cellq[i]]; deposited += phi * dq
        act = act | newact
        w, o, rs, cw, Mf_e = masses(r, act); a, Menc, re = acc_shells(r, act, w, o, cw, Mf_e); v[act] += 0.5 * dt * a[act]
        n += 1
        if t >= 0.5 * t0 and (n % 20 == 0 or t >= t0):
            hist_t.append(t); hist_c.append([enclosed(R_) for R_ in RB])
        if not (np.all(np.isfinite(r)) and np.all(np.isfinite(rho)) and np.all(np.isfinite(mom))): ok = False; why = "nan"; break
    fin = [enclosed(R_) for R_ in RB]
    ww = np.where(act, (1 - phi) * dq, dq)
    tot = (float(corec(np.array([10 * rta]))[0]) + float(np.sum(ww)) + float(np.sum(rho * V)) - floor_mass + escaped) / Ct
    if ok and n >= nmax: ok = False; why = "nmax"
    if ok and abs(tot - 1) > 1e-9: ok = False; why = f"charge {tot - 1:.2e}"
    ht = np.array(hist_t); hc = np.array(hist_c) if hist_c else np.zeros((0, 2))
    return dict(ok=bool(ok and t >= t0 * (1 - 1e-9)), why=why, steps=n, t0_Gyr=t0, frac=fin, charge_err=tot - 1, escaped_frac=escaped / Ct,
                ht=ht, hc=hc)

def span(o, T):
    ht, hc = o["ht"], o["hc"]
    if ht.size < 2: return 0.0
    m = (hc[:, 0] >= T[0]) & (hc[:, 1] >= T[1]); dt = np.diff(np.concatenate([[0.5 * o["t0_Gyr"]], ht])); return float(np.sum(dt[m]))

def rec_of(o, p):
    reach = o["ok"] and o["frac"][0] >= p["T"][0] and o["frac"][1] >= p["T"][1]
    return dict(ok=o["ok"], why=o.get("why"), steps=o["steps"], t0_Gyr=o["t0_Gyr"], frac=o["frac"], T=p["T"], Rec=p["Rec"],
                lift=[o["frac"][i] - p["Rec"][i] for i in (0, 1)], need=[p["T"][i] - p["Rec"][i] for i in (0, 1)], reach=bool(reach),
                span_Gyr=span(o, p["T"]), charge_err=o.get("charge_err", o.get("charge_total", 1.0) - 1), escaped_frac=o.get("escaped_frac", 0.0))

MUS = (3.0, 1.0, 0.3)
if MODE == "V":
    P("FXG13 A5 validation (before any record number)")
    a = v1(); P(f"  V1 dam break: L1 {a['L1']:.4f} (h* {a['h_star']:.5f}, u* {a['u_star']:.5f}, shock {a['shock_speed']:.5f}) -> {'PASS' if a['ok'] else 'FAIL'}")
    b = v2(); P(f"  V2 n = 1 polytrope: L1 {b['L1']:.4f}, half-mass radius {b['rhalf_rel']:+.4f} ({b['steps']} steps) -> {'PASS' if b['ok'] else 'FAIL'}")
    dump(os.path.join(PARTS, "valid.json"), dict(V1=a, V2=b, peak_rss_GB=rss(), wall_s=time.time() - T0W))
    open(os.path.join(PARTS, "valid.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if (a["ok"] and b["ok"]) else 1)

if MODE == "RUN":
    ft, phi = sys.argv[2], float(sys.argv[3]); PR, k0 = chain_profiles(); res = dict(k0=k0[ft], runs={})
    for grp in ("kids", "xcop"):
        for j, p in enumerate(PR[ft][grp]):
            for mu in MUS:
                t = time.time(); o = run5(p, mu, phi); rr = rec_of(o, p); rr["wall_s"] = time.time() - t
                key = f"{ft}|{grp}{j}|mu{mu:g}|phi{phi:g}"; res["runs"][key] = rr
                P(f"  {key}: ok {rr['ok']} ({rr['why']}) steps {rr['steps']} t0 {rr['t0_Gyr']:.2f}; C/C_tot {rr['frac'][0]:.3f} / {rr['frac'][1]:.3f} "
                  f"(U-shape {p['T'][0]:.3f} / {p['T'][1]:.3f}; record {p['Rec'][0]:.3f} / {p['Rec'][1]:.3f}); lift {rr['lift'][0]:+.3f} / {rr['lift'][1]:+.3f}; "
                  f"reach {rr['reach']}; span {rr['span_Gyr']:.2f} Gyr; escaped {rr['escaped_frac']:.3f}; charge err {rr['charge_err']:.1e}; {rr['wall_s']:.0f} s")
                res["peak_rss_GB"] = rss(); dump(os.path.join(PARTS, f"run_{ft}_{phi:g}.json"), res)
                open(os.path.join(PARTS, f"run_{ft}_{phi:g}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0)

if MODE == "CTRL":
    PR, k0 = chain_profiles(); C = dict(k0=k0, K1=k1())
    J4 = json.load(open(os.path.join(HERE, "..", "A4", "fxg13a4.json")))
    for ft in FEET:
        p = PR[ft]["kids"][2]; o = run5(p, 1.0, 0.0); a4 = J4["runs"][f"{ft}|kids2|muinf"]["frac"]
        C[f"K4|{ft}"] = dict(frac=o["frac"], a4=a4, maxdiff=max(abs(o["frac"][i] - a4[i]) for i in (0, 1)))
        P(f"  K4 [{ft}] phi = 0: {o['frac']} vs A4 {a4}")
    p = PR["canonical"]["kids"][2]; lo = run5(p, 1.0, 1.0, NC=192); hi = run5(p, 1.0, 1.0, NC=384)
    C["K5"] = dict(lift_192=lo["frac"][0] - p["Rec"][0], lift_384=hi["frac"][0] - p["Rec"][0], ok192=lo["ok"], ok384=hi["ok"])
    P(f"  K5 resolution: lift at 1.42 Mpc {C['K5']['lift_192']:+.4f} (192) vs {C['K5']['lift_384']:+.4f} (384)")
    C["peak_rss_GB"] = rss(); dump(os.path.join(PARTS, "ctrl.json"), C); open(os.path.join(PARTS, "ctrl.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)

if MODE == "MUTATE":
    PR, k0 = chain_profiles(); M = {}
    for ft in FEET:
        p = PR[ft]["kids"][2]; a = run5(p, 1.0, 1.0); b = run5(p, 1.0, 1.0, kom_override=0.0); d = b["frac"][0] - a["frac"][0]
        M[ft] = dict(base=a["frac"], pressure_off=b["frac"], delta_1p42=d, ok_base=a["ok"], ok_off=b["ok"], bites=abs(d) > 0.01)
        P(f"  MUTATE [{ft}] pressure off at mu = 1, phi = 1: C(<1.42)/C_tot {a['frac'][0]:.3f} -> {b['frac'][0]:.3f} (delta {d:+.3f}) -> {'BITES' if abs(d) > 0.01 else 'DOES NOT BITE'}")
    M["peak_rss_GB"] = rss(); dump(os.path.join(HERE, "fxg13a5_MUTATE.json"), M); open(os.path.join(HERE, "fxg13a5_MUTATE.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0 if all(M[ft]["bites"] for ft in FEET) else 1)

if MODE == "WORDS":
    V = json.load(open(os.path.join(PARTS, "valid.json"))); C = json.load(open(os.path.join(PARTS, "ctrl.json")))
    RES = dict(lane="FXG13 A5", criteria="e3650d4724", validation=V, controls=C, runs={}, checks={}, words={},
               note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
    for ft in FEET:
        for phi in (1.0, 0.5): RES["runs"].update(json.load(open(os.path.join(PARTS, f"run_{ft}_{phi:g}.json")))["runs"])
    def chk(n, ok, **kw): RES["checks"][n] = dict(ok=bool(ok), **kw); P(f"  CHECK {n}: {'PASS' if ok else 'FAIL'} {kw}")
    chk("V1_dam_break", V["V1"]["ok"], L1=V["V1"]["L1"]); chk("V2_n1_polytrope", V["V2"]["ok"], L1=V["V2"]["L1"], rhalf=V["V2"]["rhalf_rel"])
    for ft in FEET: chk(f"K0|{ft}", abs(C["k0"][ft] - 0.0129) <= 1e-4, xcop_mean=C["k0"][ft])
    chk("K1", abs(C["K1"]) <= 1e-3, rel=C["K1"])
    chk("K2_charge", all(abs(v["charge_err"]) <= 1e-9 for v in RES["runs"].values()), max_err=max(abs(v["charge_err"]) for v in RES["runs"].values()))
    for ft in FEET: chk(f"K4|{ft}", C[f"K4|{ft}"]["maxdiff"] <= 1e-9, maxdiff=C[f"K4|{ft}"]["maxdiff"])
    chk("K5_resolution", C["K5"]["ok192"] and C["K5"]["ok384"] and abs(C["K5"]["lift_192"] - C["K5"]["lift_384"]) <= 0.03, **C["K5"])
    vok = V["V1"]["ok"] and V["V2"]["ok"]
    for ft in FEET:
        allvalid = vok; reach = []; best = None
        for mu in MUS:
            for phi in (1.0, 0.5):
                ks = [RES["runs"][f"{ft}|kids{j}|mu{mu:g}|phi{phi:g}"] for j in range(5)]
                allvalid &= all(k["ok"] for k in ks + [RES["runs"][f"{ft}|xcop{j}|mu{mu:g}|phi{phi:g}"] for j in range(7)])
                if vok and all(k["ok"] for k in ks) and sum(k["reach"] for k in ks) >= 3: reach.append((mu, phi))
                ml = [float(np.median([k["lift"][i] for k in ks])) for i in (0, 1)]
                if best is None or ml[0] > best[2][0]: best = (mu, phi, ml)
        need = [float(np.median([RES["runs"][f"{ft}|kids{j}|mu3|phi1"]["need"][i] for j in range(5)])) for i in (0, 1)]
        w = "TRANSIENT REACHES U-SHAPE" if reach else ("FALLS SHORT" if allvalid else "NOT DECIDED")
        RES["words"][ft] = dict(word=w, reach=reach, best_mu=best[0], best_phi=best[1], best_lift_median=best[2], need_median=need,
                                short_by=[need[i] - best[2][i] for i in (0, 1)], all_valid=allvalid,
                                spans_Gyr_max=max(v["span_Gyr"] for k, v in RES["runs"].items() if k.startswith(ft + "|")))
        P(f"WORD [{ft}] {w}: best (mu {best[0]:g}, phi {best[1]:g}) median lift {best[2][0]:+.3f} / {best[2][1]:+.3f} vs needed {need[0]:+.3f} / {need[1]:+.3f}; "
          f"short by {need[0] - best[2][0]:.3f} / {need[1] - best[2][1]:.3f}; longest span {RES['words'][ft]['spans_Gyr_max']:.2f} Gyr")
    RES["peak_rss_GB"] = rss(); dump(os.path.join(HERE, "fxg13a5.json"), RES); open(os.path.join(HERE, "fxg13a5.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0 if all(c["ok"] for c in RES["checks"].values()) else 1)

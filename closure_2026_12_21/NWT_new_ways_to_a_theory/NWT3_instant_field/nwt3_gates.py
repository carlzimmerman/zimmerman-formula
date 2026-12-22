#!/usr/bin/env python3
"""NWT3 part 2: gates for the constraint-field constructions E1-E5 (CANDIDATES.md, CANDIDATES_R2.md).
    python3 -B nwt3_gates.py          -> nwt3_gates.out / .json
    python3 -B nwt3_gates.py MUTATE   -> nwt3_gates_MUTATED.out / .json   (law switched off in the web by hand: G14 words must flip)
Information only; adopts nothing. Footings never pooled. kappa = 1/2, 5.41, L* FITTED."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
if not hasattr(np, 'trapezoid'): np.trapezoid = np.trapz
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
MUT = "MUTATE" in sys.argv; TAG = "_MUTATED" if MUT else ""; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, PC, C = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 2.99792458e8; KPC, MPC, GYR = 1e3 * PC, 1e6 * PC, 3.15576e16
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y); lam_ = lambda y: -(1 / y) / (2 * np.sqrt(0.25 + 1 / y)); WT = lambda y: nu(y) - 1; WL = lambda y: nu(y) - 1 + lam_(y)
Wm = (lambda y: (2 * WT(y) + WL(y)) / 3) if not MUT else (lambda y: 0 * y + 1e-6)
pull = lambda gN, a0: -gN / 2 + np.sqrt(gN * gN / 4 + gN * a0)         # extra pull p
h, Om = 0.674, 0.315                                                      # replaced below by SHO30's own values
src = open(os.path.join(HERE, "..", "..", "SHO_shutoff_swing", "SHO30_healthy_model_a", "sho30.py")).read()
import re
m_ = re.search(r"\bh, *Om[^=\n]*= *([0-9.]+), *([0-9.]+)", src) or re.search(r"\bOm, *h[^=\n]*= *([0-9.]+), *([0-9.]+)", src); hs = re.search(r"\bh *= *(0\.\d+)", src); os_ = re.search(r"\bOm *= *(0\.\d+)", src)
P("NWT3 gates" + (" MUTATE (law off in the web by hand)" if MUT else "") + ". Information only; footings never pooled; kappa = 1/2 FITTED")
if m_:
    x1, x2 = map(float, m_.groups()); h, Om = (x1, x2) if "h, Om" in m_.group(0) or "h,Om" in m_.group(0) else (x2, x1)
elif hs and os_: h, Om = float(hs.group(1)), float(os_.group(1))
P(f"h = {h}, Omega_m = {Om} (SHO30's)"); OL = 1 - Om; H0 = h * 1e5 / MPC; fb = 1 / 6.41

P("\n== 1. Solar System, screened by l = L* = 25 pc (all constructions carry a screen; E1 carries SHO30's rows)")
l = 25 * PC; gs = G * MS / (2 * l * l); q2 = 3 * G * MS / l ** 3; tide = 1.8e-10 / (8.2 * KPC); W1 = gs / (G * MS / AU ** 2)
P(f"   leaf scalar inside l: constant pull GM/(2 l^2) = {gs:.1e} m/s^2 (line 6.9e-15); quadrupole at most 3GM/l^3 + tide of the Galactic part = {q2 + tide:.1e} s^-2 (line 5.2e-27)")
check("G1_G3", gs < 6.9e-15 and q2 + tide < 5.2e-27, "E2 to E5 meet G1 and G3 on both footings (no a0 enters inside l)")
for nm, r in (("1 AU", AU), ("Saturn", 9.58 * AU)): w_ = gs / (G * MS / r ** 2); P(f"   {nm}: W = {w_:.1e}, alpha1 = {-8 * w_:.1e} (line 1e-4), alpha2 = {-w_:.1e} (line 4e-7)")
wu = {f: A0[f] / (G * MS / AU ** 2) for f in FOOT}; P("   without a screen: W at 1 AU = " + " / ".join(f"{wu[f]:.1e}" for f in FOOT) + f", alpha1 {-8 * wu['alt']:.1e}, alpha2 {-wu['alt']:.1e}: G9 would pass, G1 and G3 would not")
check("G9", 8 * W1 < 1e-4 and W1 < 4e-7, "alpha1 = -8W/(1+W), alpha2 = -W/(1+W) (nwt3_count.py), within the lines")

P("\n== 2. G4: light and matter on their own metric (E2, E3) against tensor waves on g")
for f in FOOT:
    Mb, a0 = 6e10 * MS, A0[f]; phi = lambda r: quad(lambda q: pull(G * Mb / q ** 2, a0), r, 1 * MPC, limit=200)[0]
    I = quad(lambda r: 2 * phi(r) / C ** 2, 8.2 * KPC, 1 * MPC, limit=100)[0]; dc = I / (40 * MPC); RES["dc_" + f] = dc
    P(f"[{f}] Milky Way part alone, law cut at 1 Mpc: mean (c_light - c_tensor)/c over 40 Mpc = {dc:.1e}, arrival shift {I / C / 86400:.0f} days (seen: 1.7 s; window 7e-16 to 3e-15)"); check("G4_two_metrics_fail_" + f, dc > 3e-15, f"E2 and E3 FAIL G4, by a factor {dc / 3e-15:.0e}")
P("   One metric (E1, E4, E5): the constraint and the law hold no traceless K_ij and no spatial curvature, so c_T = c exactly. But then the law sits on the lapse and reads ALL mass.")
P("   So 'baryons only' and G4 exclude each other in this class, unless light also stays on g; then lensing carries no law (G5).")

P("\n== 3. G14: growth")
kv = np.geomspace(1e-5, 1e2, 6000); Gam = Om * h
def T(q_): q = q_ / (Gam * h); return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
Pk = kv ** 0.965 * T(kv) ** 2; xw = kv * 8 / h; wn = 3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3; itg = lambda F: float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(kv)))
Pk *= 0.81 ** 2 / itg(Pk * wn ** 2 * kv ** 2 / (2 * math.pi ** 2)); grms = 1.5 * H0 ** 2 * Om * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC
def Dl(a_): u = np.linspace(1e-6, a_, 4000); F = (u * np.sqrt(Om * u ** -3 + 1 - Om)) ** -3; return 2.5 * Om * math.sqrt(Om * a_ ** -3 + 1 - Om) * float(np.sum(0.5 * (F[1:] + F[:-1]) * np.diff(u)))
D1 = Dl(1.0); agr = np.geomspace(1e-9, 1, 400); Dg = np.array([Dl(q) if q > 1e-4 else q for q in agr]) / D1; P(f"   web field today {grms:.2e} m/s^2 (SHO30: 9.52e-13)")
E = lambda a_: math.sqrt(Om * a_ ** -3 + 1 - Om)
def run(kH, lam0, afun, x0=0.05):
    """finite lam0: SHO30's reduced system (its lambda K^2). lam0 = inf: E1, lambda (K - Kbar)^2 with lambda -> oo, GR background, own reduction (nwt3_e1_reduction.py):
    L/M = 3a^3 V^2 + (alpha a k^2/2) p'^2 + a k^2 (Z^2 + 2 Z p') - a k^2 r p^2/2 - (3/4) r^2 a^3 p^2 (total derivatives dropped),  V = Z' - H p',  r = rho/M"""
    inf = math.isinf(lam0); ai = Om * (x0 / kH) ** 2; k2 = kH * kH; fac = 1.0 if inf else math.sqrt(1 + 1.5 * lam0)
    def f(Nn, y):
        a_ = math.exp(Nn); hh = E(a_) / fac; S, u, p, q, d = y; alp = afun(a_, d); pd = q / (a_ * alp); r = 3 * Om / a_ ** 3
        if inf: # scaled variables: u = 6V/H, H p, q/a
            dlh = -r / (2 * hh * hh); pd = q / alp; Zd = hh * u / 6 + hh * pd
            return np.array([Zd / hh, 2 * k2 * (S + pd) / (a_ ** 2 * hh * hh) - (3 + dlh) * u, pd + dlh * p, -(2 + 3 * r * a_ ** 2 / k2) * (u / 6 + r * p / (2 * hh * hh)) - q, -(k2 / a_ ** 2 + 1.5 * r) * p / hh ** 2])
        Sd = lam0 * u / (2 * (2 + 3 * lam0) * a_ ** 3); ud = 2 * a_ * k2 * (pd + S + hh * p); qd = -2 * a_ * Sd - 3 * lam0 * a_ * r * p / (2 + 3 * lam0)
        return np.array([Sd, ud, pd, qd, 2 * Sd / lam0 - k2 * p / a_ ** 2]) / hh
    return solve_ivp(f, (math.log(ai), 0.0), [1.0, 0, 0, 0, 0], method="Radau", rtol=1e-7, atol=1e-10, dense_output=True)
def grow_clock(foot, lam0, kM, W=Wm):
    kH = kM * C / (h * 1e5); base = 0.4 * kH ** 2 / Om
    def afun(a_, d): Dn = np.interp(a_, agr, Dg); ratio = max(abs(d) / (base * Dn * D1), 1.0) if a_ > 1e-3 else 1.0; Wx = max(float(W(max(grms * Dn / a_ ** 2 * ratio / A0[foot], 1e-6))), 2e-3); return 2 * Wx / (1 + Wx)
    s = run(kH, lam0, afun); return [abs(float(s.sol(math.log(a_))[4])) / (base * np.interp(a_, agr, Dg) * D1) for a_ in (1 / 3, 1.0)]
Wtrue = lambda y: (2 * WT(y) + WL(y)) / 3
ctl = {f: grow_clock(f, 4e-3, 0.05, Wtrue) for f in FOOT}; want = {"canonical": (4.36, 8.53), "alt": (4.85, 9.74)}
check("control_SHO30", all(abs(ctl[f][i] / want[f][i] - 1) < 0.02 for f in FOOT for i in (0, 1)), "finite lambda 4e-3, k 0.05, z = 2 / today: " + "; ".join(f"{f} {ctl[f][0]:.2f} / {ctl[f][1]:.2f} (SHO30 {want[f][0]} / {want[f][1]})" for f in FOOT) + ": SHO30's loss of G14 returns")
lo = grow_clock("canonical", math.inf, 0.2, lambda y: 0 * y); sl = run(3000.0, math.inf, lambda a_, d: 1.0); i_ = [abs(float(sl.sol(math.log(q))[4])) for q in (0.02, 0.05)]
pw = math.log(i_[1] / i_[0]) / math.log(2.5); check("E1_known_answers", abs(lo[0] - 1) < 0.02 and abs(lo[1] - 1) < 0.02 and abs(pw - 0.25 * (-1 + math.sqrt(1 + 24 * 2))) < 0.03, f"E1 with the law off grows as standard ({lo[0]:.3f} / {lo[1]:.3f}); with a constant W = 1 deep in matter era the growth power is {pw:.3f}, ordinary clumping with G(1+W): {0.25 * (-1 + math.sqrt(49)):.3f}")
def fluids(foot, kind, sfac=lambda a_: 1.0, ai=1 / 1090.0):
    """two fluids below the horizon. kind 'all': law on all mass, one metric. 'bar': baryons feel a law sourced by baryons; cold dark energy feels Newton only"""
    a0 = A0[foot]; fc = 1 - fb; D0 = np.interp(ai, agr, Dg)
    def f(Nn, y, law):
        a_ = math.exp(Nn); db, vb, dc, vc = y; e2 = E(a_) ** 2; X = 1.5 * Om * a_ ** -3 / e2; fr = 2 - 1.5 * Om * a_ ** -3 / e2; dm = fb * db + fc * dc
        scale = grms / a_ ** 2; Wb = Wc = 0
        if law and kind == "all": Wb = Wc = float(Wm(max(scale * dm / a0, 1e-7))) * sfac(a_); Sb = Sc = dm * (1 + Wb)
        elif law: Sc = dm; Sb = dm + fb * db * float(Wm(max(scale * fb * abs(db) / a0, 1e-7))) * sfac(a_)
        else: Sb = Sc = dm
        return [vb, X * Sb - fr * vb, vc, X * Sc - fr * vc]
    y0 = [1e-3 * D0, 0.0, D0 / fc, D0 / fc]; r = {}
    for law in (0, 1): s = solve_ivp(f, (math.log(ai), 0), y0, args=(law,), rtol=1e-8, atol=1e-12, dense_output=True); r[law] = [fb * s.sol(math.log(q))[0] + fc * s.sol(math.log(q))[2] for q in (1 / 3, 1.0)]
    return [r[1][i] / r[0][i] for i in (0, 1)]
for f in FOOT:
    e1 = {k_: grow_clock(f, math.inf, k_) for k_ in (0.05, 0.2)}; e4 = fluids(f, "all"); e2b = fluids(f, "bar"); RES["growth_" + f] = {"E1": e1, "E2a_E4": e4, "E2b": e2b}
    P(f"[{f}] growth over the standard one, z = 2 / today: E1 k 0.05 {e1[0.05][0]:.2f} / {e1[0.05][1]:.2f}, k 0.2 {e1[0.2][0]:.2f} / {e1[0.2][1]:.2f}; E2a and E4 (law on all mass, on everywhere) {e4[0]:.2f} / {e4[1]:.2f}; E2b (law reads baryons only) {e2b[0]:.2f} / {e2b[1]:.2f}")
    for n, v in (("E1", e1[0.05][0]), ("E2a_E4", e4[0]), ("E2b", e2b[0])): check(f"G14_{n}_{f}_fails", v > 1.02, f"{n} FAILS G14 (line 1.02)")
P("\n   E5: the key at the web's expansion, x = 3H/theta_*")
def sfac_of(ver, eta, w=0.03):
    ts = eta * 3 * math.sqrt(OL); soft = lambda x: w * np.logaddexp(0, (1 - x) / w); s = lambda x: soft(x) / soft(0); return lambda a_: float(s((3 * E(a_)) / ts if ver == "L" else 1 / eta))
sg = math.sqrt(itg((Pk * kv ** 2 / (2 * math.pi ** 2)) * (kv < 0.2)))
for f in FOOT:
    row = []
    for ver in "LK":
        for eta in (0.3, 0.5, 0.7, 0.9): g_ = fluids(f, "all", sfac_of(ver, eta)); row.append(f"{ver} eta {eta}: {g_[0]:.3f}/{g_[1]:.3f}"); RES[f"E5_{ver}_{eta}_{f}"] = g_
    P(f"[{f}] growth z = 2 / today: " + "; ".join(row))
    if not MUT: check("G14_E5_" + f, RES[f"E5_L_0.7_{f}"][0] < 1.02 and RES[f"E5_K_0.7_{f}"][0] < 1.02, "with the key the mean web is law-free and growth is standard: E5 meets the growth line for eta <= 0.7")
P(f"   density contrast needed to switch the law on in a linear patch today (f = 0.52): eta 0.5: {3 * (1 - 0.5 * math.sqrt(OL)) / (3 * 0.52) * 3 / 1:.1f}, against an rms of {sg:.2f} for k < 0.2 per Mpc; the scatter was not integrated beyond this")

P("\n== 4. Static force from a key that changes with time (E5-K): a = -d/dt(1/theta_*) grad [G_s * (e/rho_s)]")
def e_en(gN, a0): # (1/4 pi G) Int_0^gN p dg
    return quad(lambda q: pull(q, a0), 0, gN)[0] / (4 * math.pi * G)
q0 = 0.5 * Om - OL
for f in FOOT:
    a0, Mb = A0[f], 6e10 * MS; X = 30 * KPC; out = []
    gg = np.geomspace(1e-20, 1e-7, 300) ; ee = np.array([e_en(q, a0) for q in gg])
    for ls in (30 * KPC, 100 * KPC, 300 * KPC):
        r = np.linspace(1 * KPC, 1 * MPC, 1500); mu = np.linspace(-1, 1, 201); R_, U_ = np.meshgrid(r, mu, indexing="ij"); Gs = lambda d2: 3 / (4 * math.pi * ls ** 3) * (1 + d2 / ls ** 2) ** -2.5
        psi = np.interp(np.log(G * Mb / R_ ** 2), np.log(gg), ee) / (Mb * Gs(R_ ** 2) + fb * Om * 3 * H0 ** 2 / (8 * math.pi * G))
        F = lambda x_: np.trapezoid(np.trapezoid(2 * math.pi * R_ ** 2 * psi * Gs(R_ ** 2 + x_ ** 2 - 2 * R_ * x_ * U_), mu, axis=1), r); grad = (F(X * 1.02) - F(X * 0.98)) / (0.04 * X)
        for eta in (0.7,): acc = (1 + q0) / (3 * eta) * abs(grad); out.append((ls / KPC, acc / pull(G * Mb / X ** 2, a0)))
    RES["static_" + f] = out; P(f"[{f}] 6e10 Msun at 30 kpc, today, eta 0.7: extra static pull over the law's own, smoothing 30 / 100 / 300 kpc: " + " / ".join(f"{q:.2g}" for _, q in out) + " (line 0.1)")
    P("   " + ("over the line at every length" if min(q for _, q in out) > 0.1 else "under the line at " + ", ".join(f"{q_:.0f}" for q_, v_ in out if v_ <= 0.1) + " kpc: the hand estimate (unit-free key far over the line) was WRONG; E5-K is not stopped here. For eta 0.3 multiply by 2.3"))
P("\n== 5. Is the law state reached? Top-hat, matter with the key; GR turnaround at z = 2")
def tophat(foot, Mb, ver, eta, ls, key=True, law=True, w=0.05, lin=False, nobg=False):
    """uniform patch M (baryons + cold), law read from its EXCESS mass over the cosmic mean; key s(theta_s/theta_*), theta_s = -d ln rho_s/dt, rho_s = mean + excess/(4 pi/3 (R^2+l^2)^1.5)"""
    a0 = A0[foot]; Mt = Mb * 6.41; soft = lambda x: w * np.logaddexp(0, (1 - x) / w); s0 = float(soft(0.0)); s = lambda x: float(soft(x)) / s0; sp = lambda x: -1 / (1 + math.exp(min(max(-(1 - x) / w, -700), 700))) / s0
    if lin: s = lambda x: 1 - x; sp = lambda x: -1.0
    gg = np.geomspace(1e-22, 1e-6, 1500); pp = pull(gg, a0); ee = np.concatenate([[0], np.cumsum(0.5 * (pp[1:] + pp[:-1]) * np.diff(gg))]) / (4 * math.pi * G); ei = lambda q: np.interp(q, gg, ee)
    zi = np.linspace(0, 1, 81); zz = np.linspace(0, 1, 41); rho0 = Om * 3 * H0 ** 2 / (8 * math.pi * G) * (1e-9 if nobg else 1)
    at = lambda t: (Om / OL) ** (1 / 3) * math.sinh(1.5 * math.sqrt(OL) * H0 * t) ** (2 / 3)
    def En(R, Mx, Ro): q = R * (Ro / R) ** zz; return 4 * math.pi * (R ** 3 * np.trapezoid(ei(G * Mx / R ** 2 * zi) * zi ** 2, zi) + np.trapezoid(ei(G * Mx / q ** 2) * q ** 3, zz) * math.log(Ro / R))
    def geo(R, t):
        rb = rho0 / at(t) ** 3; H_ = H0 * E(at(t)); V3 = 4 / 3 * math.pi * R ** 3; Vl = 4 / 3 * math.pi * (R * R + ls * ls) ** 1.5; Mx = max(Mt - rb * V3, 1e-6 * Mt); rs = rb + Mx / Vl
        return Mx, 3 * H_ * rb * (1 - V3 / Vl) / rs, (4 * math.pi * R * R * rb + Mx * 3 * R / (R * R + ls * ls)) / Vl / rs, (eta * 3 * H0 * math.sqrt(OL) if ver == "L" else eta * 3 * H_)
    def vel(p, R, t):
        if not key: return p / (0.6 * Mt)
        Mx, A, B, ts = geo(R, t); e_ = En(R, Mx, RO); mom = lambda V: 0.6 * Mt * V + sp((A + B * V) / ts) * B / ts * e_; lo, hi = p / (0.6 * Mt) - 1, p / (0.6 * Mt) + 1.1 * B / ts * e_ / min(s0, 1) / (0.6 * Mt) + 1; lo -= 1e-6 * abs(lo); hi += 1e-6 * abs(hi); return brentq(lambda V: mom(V) - p, lo, hi, xtol=1e-4, rtol=1e-13)
    def rhs(t, y):
        R, p = max(y[0], 2 * KPC), y[1]; V = vel(p, R, t); f = 0.6 * Mt * (-G * Mt / R ** 2 + H0 ** 2 * OL * R)
        if law:
            Mx, A, B, ts = geo(R, t); Ro = RO; d = 1e-4 * R; dE = (En(R + d, Mx, Ro) - En(R - d, Mx, Ro)) / (2 * d)
            if key: x = (A + B * V) / ts; g1, g2 = geo(R + d, t), geo(R - d, t); f += s(x) * dE + sp(x) * En(R, Mx, Ro) * ((g1[1] - g2[1]) + (g1[2] - g2[2]) * V) / (2 * d) / ts
            else: f += dE
        return [V, f]
    tof = lambda z: quad(lambda a_: 1 / (a_ * E(a_)), 0, 1 / (1 + z))[0] / H0; t2, tn = tof(2), tof(0); Rta = (8 * G * Mt * t2 ** 2 / math.pi ** 2) ** (1 / 3); th = 0.8; RO = Rta + max(ls, Rta)
    ti = t2 / math.pi * (th - math.sin(th)); Ri = Rta / 2 * (1 - math.cos(th)); Vi = math.sqrt(2 * G * Mt * (1 / Ri - 1 / Rta)); pi_ = 0.6 * Mt * Vi
    if key: Mx, A, B, ts = geo(Ri, ti); pi_ += sp((A + B * Vi) / ts) * B / ts * En(Ri, Mx, RO)
    ev = lambda t, y: vel(y[1], max(y[0], 2 * KPC), t); ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (ti, 40 * GYR), [Ri, pi_], method="LSODA", rtol=1e-6, atol=[1e-3 * KPC, 1e-6 * 0.6 * Mt * Vi], events=ev); done = len(sol.t_events[0]) > 0
    return (sol.t[-1] / GYR if done else math.inf), sol.y[0][-1] / KPC, t2 / GYR, tn / GYR, Rta / KPC
if not MUT:
    q1 = tophat("canonical", 6e10 * MS, "L", 0.7, 0, key=False, nobg=True)[0]; q2_ = tophat("canonical", 6e10 * MS, "L", 0.7, 0, lin=True, nobg=True)[0]
    check("linear_key_is_inert", abs(q2_ / q1 - 1) < 0.01, f"a key that is a straight line in the expansion adds only a total derivative: turnaround {q2_:.4f} Gyr against {q1:.4f} with the law always on. Only the bend of the key acts")
allrows = {}
for f in (FOOT if not MUT else ()):
    for Mb in (1e9, 6e10):
        M_ = Mb * MS; n0 = tophat(f, M_, "L", 1, 0, key=False, law=False); full = tophat(f, M_, "L", 1, 0, key=False)
        P(f"[{f}] {Mb:g} Msun of baryons: turnaround without the law {n0[0]:.2f} Gyr (radius {n0[4]:.0f} kpc), law always on {full[0]:.2f} Gyr; today {n0[3]:.1f}")
        for ver in "LK":
            row = {(eta, ls): tophat(f, M_, ver, eta, ls * KPC) for eta in (0.3, 0.7, 0.9) for ls in (0, 100, 300)}; allrows[(f, Mb, ver)] = {q: v[0] / full[0] for q, v in row.items()}
            P(f"   key {ver}, (eta, smoothing kpc): " + ", ".join(f"({a}, {b}) {v[0]:.1f}" for (a, b), v in row.items()) + " Gyr"); RES[f"tophat_{f}_{Mb:g}_{ver}"] = {"newton": n0[0], "law_on": full[0], **{f"{a}_{b}": v[0] for (a, b), v in row.items()}}
for f in (FOOT if not MUT else ()):
    for ver in "LK":
        ok = [q for q in allrows[(f, 1e9, ver)] if all(allrows[(f, m, ver)][q] <= 1.2 for m in (1e9, 6e10))]; RES[f"E5_{ver}_reached_{f}"] = [list(q) for q in ok]
        P(f"[{f}] E5-{ver}: settings for which both masses reach the law state within the 20 per cent line: {ok if ok else 'NONE'}  -> {'OPEN' if ok else 'FAILS AT G10'}")

P("   The frozen line is hard: even a patch with no law at all misses it (3.38 Gyr against under 1). A fairer test, added after these numbers (DEPARTURES D4):")
P("   (a) turnaround no later than 1.2 x the law-free one; (b) a galaxy standing alone today has the law at 90 per cent or more, x = 3H (mean/rho_s)/theta_* giving s >= 0.9. Baryons 1e7 to 1e11 Msun (SPARC's range), one setting for all")
best = {}
for f in (FOOT if not MUT else ()):
    for ver in "LK":
        res = []
        for eta in (0.3, 0.7, 1.0):
            for ls in (10, 30, 100, 300, 1000):
                okm = []
                for Mb in (1e7, 1e8, 1e9, 1e10, 1e11):
                    rb = Om * 3 * H0 ** 2 / (8 * math.pi * G); rs = rb + 6.41 * Mb * MS / (4 / 3 * math.pi * (ls * KPC) ** 3); x = (rb / rs) * (1 / eta if ver == "K" else 1 / (eta * math.sqrt(OL))); w = 0.05; sx = np.logaddexp(0, (1 - x) / w) / np.logaddexp(0, 1 / w)
                    b_ = sx >= 0.9; a_ = b_ and tophat(f, Mb * MS, ver, eta, ls * KPC)[0] <= 1.2 * 3.38; okm.append("+" if a_ else ("h" if b_ else "o"))
                res.append((eta, ls, "".join(okm)))
        mx = max(r[2].count("+") for r in res); best[f"{f}_{ver}"] = res; P(f"[{f}] key {ver}: (eta, kpc) masses 1e7..1e11, + both met, h hangs, o law off today: " + "; ".join(f"({a},{b}) {c_}" for a, b, c_ in res) + f". Best setting serves {mx} of 5 masses")
        check(f"no_length_{f}_{ver}", mx < 5, "no smoothing length serves all galaxy masses: short lengths hang at the bend, long ones wash the law out of dwarfs")
RES["fair_test"] = best

P("\n== 6. Health of the keyed law after the constraints are solved: matter's Lagrangian gains + s(theta/theta_*) e")
for f in FOOT:
    a0, Mb = A0[f], 6e10 * MS; R = 10 * KPC; rho = Mb / (4 / 3 * math.pi * (10 * KPC) ** 3); e_ = e_en(G * Mb / R ** 2, a0); ts = 0.7 * 3 * H0 * math.sqrt(OL); spp = -60 * (0.25) * 0.5 + 0  # S5'' at x = 1/4: 120 x^3 - 180 x^2 + 60 x = 5.6; s'' = -5.6
    spp = -(120 * 0.25 ** 3 - 180 * 0.25 ** 2 + 60 * 0.25); r_ = spp * e_ / (rho * ts ** 2); kg = math.sqrt(rho * ts ** 2 / (abs(spp) * e_))
    P(f"[{f}] key flat at rest (S5), at x = 1/4: s'' = {spp:.2f}, inertia rho + s'' e k^2/theta_*^2 turns negative for waves shorter than {2 * math.pi / kg / KPC:.0f} kpc: GHOST. Convex keys: s'' >= 0, inertia positive for every k"); RES["ghost_kpc_" + f] = 2 * math.pi / kg / KPC
P("\n%d FAIL %s" % (len(FAILS), FAILS))
open(os.path.join(HERE, f"nwt3_gates{TAG}.out"), "w").write("\n".join(OUT) + "\n"); json.dump({"res": RES, "fails": FAILS}, open(os.path.join(HERE, f"nwt3_gates{TAG}.json"), "w"), indent=1, default=str); sys.exit(1 if FAILS else 0)

#!/usr/bin/env python3
"""NWT8 numbers. python3 -B nwt8.py -> nwt8.out/.json ; python3 -B nwt8.py MUTATE -> nwt8_MUTATE.* (law off on the web by hand; exit 1).
MUTATE2: also the cold component kept out of galaxies by hand (G10a 0.054, the law alone; HSX synthesis) ; exit 1.
Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED."""
import os, sys, json, math
for q in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[q] = "1"
import numpy as np
from scipy.integrate import solve_ivp, quad, cumulative_trapezoid as ct
from scipy.optimize import brentq
MUT2 = "MUTATE2" in sys.argv; MUT = MUT2 or "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def chk(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); (None if ok else FAILS.append(n))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G, MS, C = 6.6743e-11, 1.98892e30, 2.99792458e8; KPC = 3.0856775814913673e19; MPC = 1e3*KPC
h, Om, fb = 0.674, 0.315, 1/6.41; OL = 1 - Om; H0 = h*1e5/MPC; E = lambda a, O=Om: math.sqrt(O*a**-3 + 1 - O)
G10 = {"canonical": 0.1051, "alt": 0.1199}; LINE10 = 0.0660
if MUT2: G10 = {"canonical": 0.054, "alt": 0.054}
#                # read: DCS1 (law on all mass, cold halo in galaxies)
WEB = 0.0 if MUT else 1.0
P("NWT8" + (" MUTATE2 (law off on the web, cold component out of galaxies, both by hand)" if MUT2 else " MUTATE (law off on the web by hand)" if MUT else "") + f"; h {h}, Omega_m {Om}")

P("\n== (i) and (ii): the galaxy, member T2 (T3 below)")
r = np.geomspace(0.05, 3e4, 3000)*KPC
def ct0(y, x): return np.concatenate([[0.0], ct(y, x)])
from scipy.linalg import solve_banded
_u = np.log(r); _du = _u[1] - _u[0]                       # y = r chi: y'' - m^2 y = r s ; in u = ln r with y = sqrt(r) v: v_uu - (1/4 + m^2 r^2) v = r^(5/2) s
def ylap(s, m):                                          # radial derivative of (Lap - m^2)^-1 s ; s spherical
    if m == 0: return ct0(s*r*r, r)/r**2
    n = len(r); d = -2/_du**2 - 0.25 - (m*r)**2; ab = np.zeros((3, n)); ab[1] = d; ab[0, 1:] = ab[2, :-1] = 1/_du**2
    ab[1, 0] += math.exp(-0.5*_du)/_du**2; v = solve_banded((1, 1), ab, r**2.5*s); return np.gradient(v/np.sqrt(r), _u, edge_order=2)/r   # inside: chi const, v ~ sqrt r
def galaxy(Mb, a0, m, b=3*KPC, it=200):
    """T3's static equations as two coupled spherical equations, Newton's method on shells (units kpc, a0):
       (Lap - m^2) chi - Lap P = 4 pi G rho,  (Lap - m^2) P = div(w D chi),  g = g_N + P'.  m = 0 returns the law."""
    q = r/KPC; b_ = b/KPC; mm = m*KPC; gN = G*Mb*r/(r*r + b*b)**1.5; gl = gN*(0.5 + np.sqrt(0.25 + a0/gN)); n = len(q)
    if m == 0: return gN, gl, 0.0
    qf = np.sqrt(q[1:]*q[:-1]); dq = np.diff(q); Af = qf**2/dq; ed = np.concatenate([[0], qf, [q[-1]]]); V = np.diff(ed**3)/3; Mf = np.concatenate([[0], (G*Mb/KPC**2/a0)*qf**3/(qf**2 + b_**2)**1.5]); src = np.append(np.diff(Mf), 0.0)
    gf = np.interp(qf, q, gl/a0); chi = np.zeros(n); chi[:-1] = -np.cumsum((gf*dq)[::-1])[::-1]; Pp = np.zeros(n); Pp[:-1] = -np.cumsum((gf/(1 + gf)*dq)[::-1])[::-1]
    damp = np.exp(-mm*q); chi = chi*damp; Pp = Pp*damp
    lap = lambda f: np.append(np.diff(np.concatenate([[0], f])), 0.0)         # flux difference; last node is the boundary
    def resid(c, p):
        x = np.diff(c)/dq; F1 = lap(qf**2*x) - lap(Af*np.diff(p)) - mm*mm*V*c - src; F2 = lap(Af*np.diff(p)) - mm*mm*V*p - lap(qf**2*x/(1 + np.abs(x))); F1[-1] = c[-1]; F2[-1] = p[-1]; return F1, F2, x
    F1, F2, x = resid(chi, Pp); nrm = lambda A, B: float(np.sqrt(np.sum(A*A/V) + np.sum(B*B/V)))
    for k in range(it):
        kf = Af/(1 + np.abs(x))**2; AB = np.zeros((7, 2*n))
        def put(ro, co, val): AB[3 + ro - co, co] += val
        I_ = np.arange(n - 1)
        for (eq, var, cof) in ((0, 0, Af), (0, 1, -Af), (1, 1, Af), (1, 0, -kf)):
            for (ri, ci, sg) in ((0, 1, 1), (0, 0, -1), (1, 1, -1), (1, 0, 1)):
                ro = 2*(I_ + ri) + eq; co = 2*(I_ + ci) + var; keep = (I_ + ri) < n - 1; np.add.at(AB, (3 + ro[keep] - co[keep], co[keep]), sg*cof[keep])
        J_ = np.arange(n - 1); AB[3, 2*J_] -= mm*mm*V[:-1]; AB[3, 2*J_ + 1] -= mm*mm*V[:-1]; AB[3, 2*n - 2] = 1; AB[3, 2*n - 1] = 1
        d = solve_banded((3, 3), AB, -np.column_stack([F1, F2]).ravel()).reshape(n, 2); st = 1.0; n0 = nrm(F1, F2)
        while True:
            T1, T2, xt = resid(chi + st*d[:, 0], Pp + st*d[:, 1])
            if nrm(T1, T2) < n0*(1 - 1e-4*st) or st < 1e-4: break
            st /= 2
        chi = chi + st*d[:, 0]; Pp = Pp + st*d[:, 1]; F1, F2, x = T1, T2, xt; ch = float(st*np.max(np.abs(np.diff(d[:, 0])/dq)/np.maximum(np.abs(x), 1e-6)))
        if ch < 1e-8: break
    return gN, gN + a0*np.interp(q, qf, np.diff(Pp)/dq), ch
_m = 1/(300*KPC); _b = 3*KPC; _s = 3*_b**2/(r*r + _b*_b)**2.5; _g = ylap(_s, _m); _i = [int(np.argmin(abs(r - q*KPC))) for q in (100, 300, 1000)]
_ex = (1 + _m*r)*np.exp(-_m*r)/r**2; chk("KA_solver", all(abs(_g[q]/_ex[q] - 1) < 0.01 for q in _i), "reach operator on a small ball against the Yukawa form at 100, 300, 1000 kpc: " + ", ".join(f"{_g[q]/_ex[q]:.4f}" for q in _i))
def _chk0():
    o = []
    for f in A0: _, g, c = galaxy(6e10*MS, A0[f], 1/(3e3*MPC)); _, gl, _ = galaxy(6e10*MS, A0[f], 0); o += [float(np.interp(R*KPC, r, g)/np.interp(R*KPC, r, gl)) for R in (10, 100, 1000)]
    return o
_o = _chk0(); chk("KA_law_returned", max(abs(v - 1) for v in _o) < 0.01, "reach 3000 Mpc returns the law at 10, 100, 1000 kpc: " + ", ".join(f"{v:.4f}" for v in _o))
at = lambda y, R: float(np.interp(R*KPC, r, y)); MB = (1e9, 6e10); RAD = (10, 30, 100)
for z in (0.0, 0.5):
    Hz = H0*E(1/(1 + z)); P(f"   z = {z}: size of the other terms in J, 6 (H r/c)^2: " + ", ".join(f"{R} kpc {6*(Hz*R*KPC/C)**2:.1e}" for R in RAD) + "; clock tilt term (600 km/s) 3 Om_m H^2 v^2/c^2 over 4 pi G rho_mean: 8e-6 at most")
    for M_ in MB:
        Mm = 4*math.pi/3*(100*KPC)**3*3*H0**2*Om*(1 + z)**3/(8*math.pi*G)
        P(f"     {M_/1:.0e} Msun: cosmic mean mass inside 100 kpc / M_b = {Mm/(M_*MS):.3f}; extra pull at 100 kpc if the galaxy sat in an otherwise EMPTY sphere: {math.sqrt(max(0, 1 - Mm/(M_*MS))):.2f} of the law (every contrast-sourced law shares this)")
def lawshare(foot, m):
    out = {}
    for M_ in MB: gN, g, ch = galaxy(M_*MS, A0[foot], m); _, gl, _ = galaxy(M_*MS, A0[foot], 0); out[M_] = [at(g, R)/at(gl, R) for R in RAD + (300, 1000)] + ([ch] if m else [0])
    return out
for f in A0:
    dev = max(6*(H0*E(1/1.5)*100*KPC/C)**2, 8e-6); RES["ii_" + f] = dev < 0.1; chk("ii_" + f, dev < 0.1, f"T2 keeps the law at 10, 30, 100 kpc, z = 0 and 0.5; largest other term {dev:.1e} (line 0.1)")

P("\n== (iii) growth")
kv = np.geomspace(1e-5, 1e2, 6000); T = lambda k: (lambda q: np.log(1 + 2.34*q)/(2.34*q)*(1 + 3.89*q + (16.1*q)**2 + (5.46*q)**3 + (6.71*q)**4)**-0.25)(k/(Om*h*h))
Pk = kv**0.965*T(kv)**2; xw = kv*8/h; wn = 3*(np.sin(xw) - xw*np.cos(xw))/xw**3; I = lambda F: float(np.trapezoid(F, kv)) if hasattr(np, "trapezoid") else float(np.trapz(F, kv))
Pk *= 0.81**2/I(Pk*wn**2*kv**2/(2*math.pi**2)); grms = 1.5*H0**2*Om*math.sqrt(I(Pk/(2*math.pi**2)))*MPC; P(f"   web field today {grms:.3e} m/s^2 (NWT3 9.52e-13)")
nu = lambda y: 0.5 + np.sqrt(0.25 + 1/y)
def Wmean(x, S2=1.0): wT, wL = 1/(1 + x), 1/(1 + x)**2; return (2*(1/(1 - wT*S2) - 1) + 1/(1 - wL*S2) - 1)/3
def grow(a0, kM=None, m0=None, hub=True, law=True, zs=(2, 0), cold=True, r0=1e-3):
    """two fluids below the horizon, law on all mass. m0: 1/reach today in 1/Mpc (proper); hub: follows H. cold False: baryons alone, started at r0 times the cold contrast"""
    O = Om if cold else Om*fb; ai = 1/1090.0; Dst = STD
    def Weff(a, d):
        if not law: return 0.0
        S2 = Sr = 1.0
        if m0: m = m0*(E(a) if hub else 1.0); S = (kM/a)**2/((kM/a)**2 + m*m); S2 = S*S; sr = (kv/a)**2/((kv/a)**2 + m*m); Sr = math.sqrt(I(Pk*sr**2)/I(Pk))
        y = max(grms/a**2*abs(d)*Sr/a0, 1e-9); return WEB*float(Wmean(y*nu(y), S2))
    def f(n, Y):
        a = math.exp(n); db, vb, dc, vc = Y; e2 = E(a, O)**2; X = 1.5*Om*a**-3/e2; fr = 2 - 1.5*O*a**-3/e2; d = fb*db + ((1 - fb)*dc if cold else 0); s = X*d*(1 + Weff(a, d)); return [vb, s - fr*vb, vc, s - fr*vc]
    D0 = Dst(ai); fc = 1 - fb; y0 = [1e-3*D0, 0, D0/fc, D0/fc] if cold else [r0*D0/fc, r0*D0/fc, 0, 0]
    s = solve_ivp(f, (math.log(ai), 0), y0, rtol=1e-7, atol=1e-12, dense_output=True); return [(lambda q: fb*q[0] + (fc*q[2] if cold else 0))(s.sol(-math.log(1 + z))) for z in zs]
def Dl(a): return 2.5*Om*E(a)*quad(lambda q: (q*E(q))**-3, 1e-9, a)[0]
D1 = Dl(1.0); STD = lambda a: Dl(a)/D1
def ratio(a0, zs=(2, 0), **k): A = grow(a0, zs=zs, **k); B = grow(a0, zs=zs, law=False); return [p/q for p, q in zip(A, B)]
KA = {"canonical": (4.76, 9.23), "alt": (5.40, 10.69)}
for f in A0:
    R = ratio(A0[f]); RES["grow_" + f] = R; P(f"[{f}] with the cold component, T2: growth over standard, z = 2 / today: {R[0]:.2f} / {R[1]:.2f} (no scale dependence below the horizon; NWT3 E4 {KA[f]})")
    if not MUT: chk("KA_NWT3_" + f, all(abs(R[i]/KA[f][i] - 1) < 0.02 for i in (0, 1)), "NWT3's E4 returned within 2 per cent")
    RES["iii_growth_" + f] = abs(R[0] - 1) <= 0.02
    ref = [STD(1/3), STD(1.0)]; row = {}
    for r0 in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3): q = grow(A0[f], cold=False, r0=r0); row[r0] = [q[i]/ref[i] for i in (0, 1)]
    RES["nocold_" + f] = row; P(f"[{f}] baryons alone, contrast over standard at z = 2 / today, by starting contrast: " + "; ".join(f"{k}: {v[0]:.2f}/{v[1]:.2f}" for k, v in row.items()))
    g2 = lambda L: grow(A0[f], cold=False, r0=10**L)[0]/ref[0] - 1
    try: L = brentq(g2, -4, 1, xtol=1e-3); q = grow(A0[f], cold=False, r0=10**L); RES["nocold_match_" + f] = [10**L, q[1]/ref[1]]; P(f"     matched at z = 2 with a starting contrast {10**L:.4f}: today {q[1]/ref[1]:.2f} times standard (line 1.02)"); nc = abs(q[1]/ref[1] - 1) <= 0.02
    except ValueError: P("     no starting contrast in 1e-4 to 10 matches z = 2"); nc = False
    RES["iii_nocold_" + f] = nc

P("\n== Rescue T3: reach 1/m")
scan = {}; SH = {}
for hub in (True, False):
    P("   reach " + ("following the expansion (m ~ H)" if hub else "constant in proper length"))
    for f in A0:
        for L in (0.3, 0.5, 1, 1.5, 2, 3, 5):
            sh = SH[(f, L)] = SH.get((f, L)) or lawshare(f, 1/(L*MPC))
            gw = [ratio(A0[f], kM=k, m0=1/L, hub=hub, zs=(2,))[0] for k in (0.05, 0.2)]; fo = [ratio(A0[f], kM=k, m0=1/L, hub=hub, zs=(3,))[0] for k in (1, 3)]
            ok2 = all(0.9 <= q <= 1.1 for M_ in MB for q in sh[M_][:3]); ok3 = max(abs(q - 1) for q in gw) <= 0.02; okf = max(abs(q - 1) for q in fo) <= 0.1; scan[(hub, f, L)] = (ok2, ok3, okf)
            P(f"   [{f}] {L} Mpc: law share 1e9 " + "/".join(f"{q:.2f}" for q in sh[1e9][:5]) + "  6e10 " + "/".join(f"{q:.2f}" for q in sh[6e10][:5]) + f" (10/30/100/300/1000 kpc; last change {max(sh[M_][5] for M_ in MB):.0e}); growth z=2 k .05/.2 {gw[0]:.3f}/{gw[1]:.3f}; z=3 k 1/3 {fo[0]:.2f}/{fo[1]:.2f}; law {'ok' if ok2 else 'LOST'}, growth {'ok' if ok3 else 'FAILS'}, forest scales {'ok' if okf else 'FAIL'}")
for f in A0:
    b2 = [L for (hu, f_, L), v in scan.items() if f_ == f and hu and v[0] and v[1]]; b3 = [L for (hu, f_, L), v in scan.items() if f_ == f and v[0] and v[1] and v[2]]
    RES["T3_lawgrowth_" + f] = b2; RES["T3_all_" + f] = b3; P(f"[{f}] reaches that keep the galaxy law and meet the growth line: {b2 or 'none'} Mpc; the forest scales too: {b3 or 'none'}")

for f in A0:                                             # DEPARTURES D3: added after the first numbers
    q = [grow(A0[f], kM=k, m0=1/L, cold=False, r0=r0, zs=(2,))[0]/STD(1/3) for L in (2, 3) for k in (0.05, 0.2) for r0 in (0.01, 0.1)]
    P(f"[{f}] T3 at 2 and 3 Mpc WITHOUT a cold component: contrast at z = 2 over standard, k 0.05 and 0.2, start 0.01 and 0.1: {min(q):.4f} to {max(q):.4f} (line 0.98 to 1.02)"); RES["T3_nocold_" + f] = [min(q), max(q)]

P("\n== The cold component falls in: G10a with the law on all mass (DCS1, read)")
for f in A0: P(f"[{f}] rms {G10[f]:.4f} dex against {LINE10}: {'meets' if G10[f] <= LINE10 else 'FAILS'}; T3 does not help, its law is whole inside 100 kpc")

P("\n== (iv), (v): information")
for f in A0:
    Mb = 6e10*MS; a0 = A0[f]; pl = lambda q: -G*Mb/q**2/2 + math.sqrt((G*Mb/q**2)**2/4 + G*Mb/q**2*a0); phi = lambda q: quad(pl, q, MPC, limit=200)[0]
    J = quad(lambda q: 2*phi(q)/C**2, 8.2*KPC, MPC, limit=100)[0]; RES["cT_" + f] = J/(40*MPC); P(f"[{f}] T1: waves ahead of light by {J/(40*MPC):.1e} on GW170817's path, Milky Way part only = {J/C/86400:.0f} days (seen 1.7 s): T1 FAILS. T2, T3: exactly c")
P("   Cassini, unscreened (stored, CQ2X1): Q2 3.114e-26 / 3.480e-26 s^-2 against 5.2e-27: T2 fails too without a screen of L* = 25 pc, a further FITTED length")
P("   alpha1 = -8W/(1+W), alpha2 = -W/(1+W) (NWT3 E1/E4 form, not rederived here): at 1 AU unscreened " + " / ".join(f"{-8*A0[f]/(G*MS/1.495978707e11**2):.1e}, {-A0[f]/(G*MS/1.495978707e11**2):.1e}" for f in A0) + "; lines 1e-4, 4e-7")

P("\n== Word"); WORD = {}
for f in A0:
    g = RES["iii_growth_" + f]; g10 = G10[f] <= LINE10
    if not RES["ii_" + f]: w = "FAILS AT (ii)"
    elif RES["iii_nocold_" + f]: w = "KEEPS THE LAW"
    elif g and g10: w = "KEEPS THE LAW"
    elif g: w = "FAILS AT (iii), at the cold component in galaxies only"
    else: w = "FAILS AT (iii)"
    if w == "FAILS AT (iii)": w += "; rescue T3 " + ("meets the growth line at " + str(RES["T3_lawgrowth_" + f]) + " Mpc but not the G10a clause" if RES["T3_lawgrowth_" + f] and not g10 else "fails the growth line too")
    WORD[f] = w; P(f"[{f}] {w}")
RES["word"] = WORD; tag = "_MUTATE2" if MUT2 else "_MUTATE" if MUT else ""
if MUT:
    base = json.load(open(os.path.join(HERE, "nwt8.json")))["word"]; ch = all(base[f] != WORD[f] for f in A0); P(f"MUTATE: words changed on both footings: {ch}")
P(f"\n{len(FAILS)} FAIL {FAILS}")
open(os.path.join(HERE, f"nwt8{tag}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, f"nwt8{tag}.json"), "w"), indent=1, default=str)
sys.exit((1 if ch else 0) if MUT else (1 if FAILS else 0))   # MUTATE must exit 1 = the word changed

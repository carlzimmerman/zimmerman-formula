#!/usr/bin/env python3
"""NWT1: least density of a passive medium that carries the law for a moving body. See CANDIDATES.md (premises P1-P8).
Information only. MUTATE=1 multiplies the f-sum by 1e6 (must exit 1 and change the word)."""
import json, os, sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.optimize import linprog
from scipy.special import wofz

MUT = os.environ.get("MUTATE") == "1"
SF = 1e6 if MUT else 1.0                       # f-sum normalisation used by the bound
G, MSUN, KPC = 6.6743e-11, 1.98847e30, 3.0856776e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LOGM, RS, WS, LS = (9.4, 10.45, 11.5), (10., 30., 100.), (100., 200., 600.), (2, 3, 5, 10)
RHOBAR = 5.41 * 0.0224 * 1.87834e-26           # kg/m^3, cold dark energy mean at z = 0
out, chk = {}, []
def say(*a): print(*a, flush=True)
def check(name, ok, val=""):
    chk.append((name, bool(ok))); say(f"  [{'PASS' if ok else 'FAIL'}] {name} {val}")

say("== 1. Claim A: the constant ==")
# dual weight h(w) = (2/pi) sqrt(1-w^2) on [-1,1]; kernel(W) = P int h/(W^2-w^2) dw = 2 inside, 2(W-sqrt(W^2-1))/W outside
th = (np.arange(4000) + .5) * np.pi / 4000; wq = np.cos(th); hq = (2/np.pi) * np.sin(th)**2 * np.pi/4000
def kern(z2): return np.sum(hq / (z2 - wq**2))
ex = lambda W: 2*(W - np.sqrt(W*W-1))/W
check("kernel outside the band equals 2(W-sqrt(W^2-1))/W", max(abs(kern(W*W)-ex(W)) for W in (1.05, 1.3, 2, 5)) < 1e-3)
rt = lambda z: 1j*np.sqrt(1-z*z)                          # sqrt(z^2-1), upper half plane, right half
kz = lambda z: 2*(z-rt(z))/z                               # closed form; real part -> 2 on the real axis, 0 < |Re z| < 1
zs = [x+.02j for x in (.1, .3, .6, .9)]
check("kernel inside the band equals 2(z-sqrt(z^2-1))/z at shift 0.02", max(abs(kern(z*z)-kz(z)) for z in zs) < 1e-3)
check("that closed form tends to 2 on the axis, from below", all(0 < 2-kz(x+1e-6j).real < 1e-3 for x in (.1, .3, .6, .9)))
xx = np.linspace(1e-3, 3, 3000)
check("Re kernel <= 2 at every shift tried", max(kz(xx+1j*e).real.max() for e in (1e-6, 1e-3, .02, .1, 1)) <= 2+1e-9)
check("kernel is negative for a growing mode (W^2 < 0)", all(kern(-g) < 0 for g in (.01, .5, 3)))
# extremal spectrum m(W) = 2 W^2/(pi sqrt(1-W^2)): chi = 1 across the band with S = 1/2
Wq = np.cos((np.arange(20000)+.5)*np.pi/40000); mq = 2*Wq**2/np.pi*np.pi/40000
chi = [np.sum(mq/(Wq**2-(x+0.005j)**2)).real for x in (0.05, .3, .6, .9)]
cz = lambda z: 1-z/rt(z)                                   # closed form of its chi; real part -> 1 on the axis
check("K4 extremal spectrum equals 1-z/sqrt(z^2-1) at shift 0.005", max(abs(c-cz(x+.005j).real) for c, x in zip(chi, (.05, .3, .6, .9))) < 1e-3)
check("K4 extremal spectrum: chi flat = 1 with S = 1/2, so 2 is sharp", max(abs(cz(x+1e-6j).real-1) for x in (.05, .3, .6, .9)) < 1e-4 and abs(mq.sum()-.5) < 1e-3, np.round(chi, 3))
# linear program: least S with Re chi >= chi(0) = 1 on the band, at finite imaginary shift
lp = {}
for eta in (0.1, 0.05, 0.025):
    Wg = np.r_[np.linspace(.005, 1.5, 700), np.geomspace(1.5, 20, 60)]; wg = np.linspace(0, 1, 200)
    K = (1/(Wg[None]**2-(wg[:, None]+1j*eta)**2)).real
    r = linprog(np.ones(Wg.size), A_ub=-K, b_ub=-np.ones(wg.size), bounds=(0, None), method="highs")
    lp[eta] = float(r.fun)
say("  linear program, least S for chi >= 1 (exact limit 0.5):", {k: round(v, 4) for k, v in lp.items()}); out["lp"] = lp
check("linear program tends to 1/2 from its own shift", abs(2*lp[.025]-lp[.05]-.5) < .03)

say("== 2. Known media ==")
def grade(chif, S, name, eps=.1):
    """largest W0 with Re chi >= (1-eps) chi0 on [0,W0]; bound ratio chi0 W0^2 (1-eps)/(2S) must be <= 1"""
    w = np.linspace(0, 6, 60001); c = np.real(chif(w+1e-9j)); c0 = c[0]
    bad = np.where(c < (1-eps)*c0)[0]; W0 = w[bad[0]] if bad.size else w[-1]
    q = c0*W0**2*(1-eps)/(2*S*SF); say(f"  {name}: chi0/S = {c0/S:.3f}, static kept to W0 = {W0:.3f}, bound ratio {q:.4f}"); return q
Zf = lambda z: 1j*np.sqrt(np.pi)*wofz(z)
gas = lambda w: 1+(w/np.sqrt(2))*Zf(w/np.sqrt(2))        # k = sigma = rho = 1, so S = 1
q = {}
J = .4                                                     # 4 pi G rho / (k sigma)^2
media = {"K1 cold gas, sound mode w^2 = 1 - 0.4 (Jeans)": lambda w: 1/(1-J-w**2),
         "K1b self-gravitating Maxwellian (Vlasov)": lambda w: gas(w)/(1-J*gas(w)),
         "K2 electron plasma, k*lD = 0.5 (Vlasov)": lambda w: gas(w)/(1+4*gas(w)),
         "K3 ideal gas at rest (Vlasov)": gas}
for n, f in media.items(): q[n] = grade(f, 1., n)
check("K1 to K3 obey the bound", all(0 < v <= 1.0001 for v in q.values()))
for n, f in list(media.items())[1:]:
    w = np.linspace(1e-6, 40, 400001); s = 2/np.pi*getattr(np, "trapezoid", getattr(np, "trapz", None))(w*np.imag(f(w)), w)
    check(f"f-sum = S for {n[:3]}", abs(s-1) < 2e-3, f"{s:.4f}")
check("K1 static boost = 4 pi G rho/omega_k^2 (lead's formula, equality)", abs(J*media["K1 cold gas, sound mode w^2 = 1 - 0.4 (Jeans)"](0.)-J/(1-J)) < 1e-12)
check("K2 static screening 1/eps = 1/(1+1/(k lD)^2)", abs(1-4*media["K2 electron plasma, k*lD = 0.5 (Vlasov)"](1e-9).real-.2) < 1e-6)
out["known"] = q

say("== 3. Counterexample hunt ==")
rng = np.random.default_rng(1221); worst = 0; nviol = 0
for _ in range(10000):
    n = rng.integers(1, 7); W = 10**rng.uniform(-2, 1, n); W = np.maximum(W, .15); g = np.clip(W*10**rng.uniform(-2, .7, n), .02, W*W/.02); s = 10**rng.uniform(-3, 0, n); s /= s.sum()
    c = (s[:, None]/(W[:, None]**2-wq[None]**2-1j*g[:, None]*np.abs(wq[None]))).sum(0).real
    av = np.sum(hq*c); worst = max(worst, av/(2*SF)); nviol += av > 2.001*SF
check("10000 random passive spectra: band average of chi never above 2 S/W0^2", nviol == 0, f"largest/limit = {worst:.3f}")
iso = 1/(1.0001-1.0)                                       # mode just above a single tested speed
say(f"  P7 dropped (one isolated speed): chi W0^2/(2S) = {iso/2:.0f}, so the bound needs every speed up to w")
say("  P2 dropped (charge/inertia = q): S -> q^2 S, needed inertial density falls as 1/q^2")
t_fill = np.sqrt(2)/np.sqrt(4*np.pi*G*RHOBAR)/3.15576e16
say(f"  P5/P8 dropped (hot atmosphere, c_s = v/sqrt2 > w, piles up r^-2 from the mean): allowed; reaches out to v/sqrt(4 pi G rho_mean)"
    f" = {2e5/np.sqrt(4*np.pi*G*RHOBAR)/KPC/1e3:.1f} Mpc at 200 km/s and needs {t_fill:.0f} Gyr of sound crossing")
out["fill_Gyr"] = t_fill

say("== 4. The law's static response and the least density ==")
N = 1200; lr = np.linspace(np.log(1e-2), np.log(3e4), N); h = lr[1]-lr[0]; r = np.exp(lr)     # kpc
def bg(Mb, a0):
    gN = G*Mb*MSUN/(r*KPC)**2; g = gN/2+np.sqrt(gN**2/4+a0*gN); x = g/a0
    Mpar, Mper = (x*x+2*x)/(1+x)**2, x/(1+x)
    fr = np.sqrt(gN/(gN+4*a0))                              # d ln g/d ln gN = (1+fr)/2
    rho = (2*(g-gN)-2*(g*(1+fr)/2-gN)*1)/(r*KPC)/(4*np.pi*G)  # (1/r^2) d(r^2(g-gN))/dr, gN ~ r^-2
    return gN, g, x, Mpar, Mper, rho
def D(Cp, Ct, l):
    """(r^2 Cp u')' - l(l+1) Ct u, integrated over cells in ln r (multiplied by r)"""
    f = .5*(Cp[1:]*r[1:]+Cp[:-1]*r[:-1])/h
    d = np.zeros(N); d[:-1] -= f; d[1:] -= f; d -= l*(l+1)*Ct*r*h
    d[0] -= Cp[0]*r[0]*l*h**0; d[-1] -= Cp[-1]*r[-1]*(l+1)*h**0      # regular inside, decaying outside (Cp ~ 1 or small)
    return sp.diags([f, d, f], [-1, 0, 1], format="csc")
one = np.ones(N)
def static(Mpar, Mper, l, i):
    b = np.zeros(N); b[i] = 1.
    f = spsolve(D(one, one, l), b); u = spsolve(D(Mpar, Mper, l), b); return f, u
def Sint(rho, f, l):
    fp = np.gradient(f, h); return np.sum(rho*(fp**2+l*(l+1)*f**2)*r*h)
tab = []
for foot, a0 in A0.items():
    for lm in LOGM:
        gN, g, x, Mp, Mt, rho = bg(10**lm, a0)
        for R in RS:
            i = np.argmin(abs(lr-np.log(R)))
            for l in LS:
                f, u = static(Mp, Mt, l, i); nu = u[i]/f[i]
                Sh = Sint(rho, f, l); Su = Sint(one, f, l)      # uniform: = |f(R)|
                for w in WS:
                    W = l*w*1e3/(R*KPC); req = {}
                    for eps in (.1, .5):
                        req[eps] = (1-eps)*(nu-1)*W**2/(8*np.pi*G)*abs(f[i])/Su/SF
                    tab.append(dict(foot=foot, logM=lm, r=R, l=l, w=w, nu_l=nu, x=x[i], rho_halo=rho[i], rho_req=req[.1],
                        short_mean=req[.1]/RHOBAR, short_mean_eps05=req[.5]/RHOBAR, B_halo=req[.1]*Su/Sh,
                        B_halo_eps05=req[.5]*Su/Sh, wmax_halo=w/np.sqrt(req[.1]*Su/Sh)))
out["table"] = tab
Gm = [t for t in tab if t["l"] == 2]
say(f"  cosmic mean {RHOBAR:.3e} kg/m^3. l = 2, eps = 0.1. short = needed uniform density / mean; B = factor by which the law's own halo is too thin")
for t in Gm:
    if t["w"] in (100., 200., 600.) :
        say(f"  {t['foot']:9s} logM {t['logM']:5.2f} r {t['r']:5.0f} w {t['w']:4.0f} nu_l {t['nu_l']:6.2f} rho_req {t['rho_req']:.2e} rho_halo {t['rho_halo']:.2e} short {t['short_mean']:.2e} B {t['B_halo']:.3g} w_max {t['wmax_halo']:.0f}")
vN = lambda t: np.sqrt(G*10**t["logM"]*MSUN/(t["r"]*KPC))/1e3
rat = [t["wmax_halo"]/vN(t) for t in Gm]; out["wmax_over_vN"] = [min(rat), max(rat)]
say(f"  w_max of the law's own halo / sqrt(G M_b/r), l = 2: {min(rat):.2f} to {max(rat):.2f}")
if not MUT:
    say("  higher l (log M 11.5, 30 kpc, w 200): " + "; ".join(f"{t['foot'][:3]} l={t['l']}: short {t['short_mean']:.2e}, B {t['B_halo']:.3g}" for t in tab if t["logM"] == 11.5 and t["r"] == 30 and t["w"] == 200))
i0 = np.argmin(abs(lr-np.log(30.))); f = static(one, one, 2, i0)[0]
check("Newton probe solver: f(R) = -R/(2l+1)/R", abs(f[i0]*30*5+1) < 5e-3, f"{f[i0]*30*5:.4f}")
gN, g, x, Mp, Mt, rho = bg(10**11.5, A0["canonical"])
mdir = np.sum(4*np.pi*rho*(r*KPC)**3*h*(r < 100))/MSUN; mex = np.interp(np.log(100), lr, (g-gN)*(r*KPC)**2/G)/MSUN
check("halo density integrates to the law's phantom mass", abs(mdir/mex-1) < .02, f"{mdir/mex:.4f}")

say("== 5. Form B's clock charge in a host: direct solution with the frequency kept ==")
def formB(foot, lm, R, w, l=2, eta=.05):
    gN, g, x, Mp, Mt, rho = bg(10**lm, A0[foot]); i = np.argmin(abs(lr-np.log(R)))
    z = l*w*1e3/(R*KPC)*(1+1j*eta); c = 4*np.pi*G*rho       # 1/s^2
    A, Bm, C = D(one, one, l), D(Mp-1, Mt-1, l), D(c, c, l); s = 1/c[i]
    K = sp.bmat([[A, Bm], [-C*s, (z*z*s)*Bm+C*s]], format="csc", dtype=complex)
    b = np.zeros(2*N, complex); b[i] = 1; u = spsolve(K, b)[:N]
    f, us = static(Mp, Mt, l, i); return ((u[i]-f[i])/(us[i]-f[i])).real
chk0 = formB("canonical", 10.45, 30., 1e-3)
check("form B at w -> 0 returns the static law", abs(chk0-1) < 1e-2, f"{chk0:.4f}")
fb = []
for foot in A0:
    for lm in LOGM:
        for R in RS:
            row = [formB(foot, lm, R, w) for w in (25., 50.)+WS]; fb.append((foot, lm, R, row))
            say(f"  {foot:9s} logM {lm:5.2f} r {R:4.0f}: share of the extra pull kept at w = 25, 50, 100, 200, 600: " + " ".join(f"{v:7.3f}" for v in row))
out["formB_share"] = fb
if not MUT:
    # band average over speeds must obey Claim A in the same model
    foot, lm, R = "canonical", 11.5, 30.; t = [t for t in Gm if t["foot"] == foot and t["logM"] == lm and t["r"] == R and t["w"] == 200.][0]
    tw = (np.arange(60)+.5)*np.pi/120; av = np.sum([np.sin(a)**2*formB(foot, lm, R, 200*np.cos(a)) for a in tw])/np.sum(np.sin(tw)**2)
    lim = .9/t["B_halo"]
    check("form B: speed-averaged share at 200 km/s is below Claim A's limit", av <= lim*1.05, f"{av:.3f} <= {lim:.3f}")

say("== 6. Satellites (information): size 1 kpc, host log M 11.5, w 200 km/s, plane-wave formula ==")
sat = []
for foot, a0 in A0.items():
    gN, g, x, Mp, Mt, rho = bg(10**11.5, a0)
    for R in (30., 100.):
        i = np.argmin(abs(lr-np.log(R)))
        for nm, M in (("radial", Mp), ("transverse", Mt)):
            v = .9*(1/M[i]-1)*(2e5/KPC)**2/(8*np.pi*G)/SF; sat.append((foot, R, nm, v/rho[i]))
            say(f"  {foot:9s} r {R:4.0f} {nm:10s} nu {1/M[i]:.2f}: needs {v:.2e} kg/m^3 = {v/rho[i]:.2e} x the host halo there")
out["sat"] = sat
say("== 7. Polarisation at the mean density ==")
for foot, a0 in A0.items():
    gN, g, x, Mp, Mt, rho = bg(10**11.5, a0); i = np.argmin(abs(lr-np.log(30.)))
    xi = (g[i]-gN[i])/(4*np.pi*G*RHOBAR)/KPC; say(f"  {foot}: displacement needed at 30 kpc {xi/1e3:.0f} Mpc = {xi/30:.1e} r")
say(f"  rate sqrt(4 pi G rho_mean) = 1/({1/np.sqrt(4*np.pi*G*RHOBAR)/3.15576e16:.0f} Gyr)")

say("== 8. Superfluid (P1 broken): wave speed instead of density. BK 2015 eqs 30, 44, fiducials m 0.6 eV, Lambda 0.2 meV, PROVISIONAL ==")
m_, L_ = .6, 2e-4; rho0 = m_**3.6*.2**1.2*1e-24; ev4 = 4.3102e18
cs = rho0*ev4/(2*L_*m_**3)*299792.458
say(f"  centre of a 1e12 Msun condensate: c_s {cs:.0f} km/s (the paper quotes 220 as typical); static law kept only for w below c_s;"
    " largest change 1/(1-w^2/c_s^2) at 220: " + ", ".join(f"w {w:.0f}: {1/(1-(w/220)**2):.2f}" for w in WS)); out["sf_cs"] = cs

words = {}
for foot in A0:
    sel = [t for t in tab if t["foot"] == foot and t["r"] == 30. and t["l"] == 2]
    lo = min(t["short_mean_eps05"] for t in sel); known = all(ok for n, ok in chk)
    words[foot] = "BOUND HOLDS" if known and lo > 3 else ("BOUND EMPTY" if known or lo <= 3 else "NOT READY")
    say(f"  {foot}: smallest shortfall at 30 kpc (eps 0.5) = {lo:.3g} -> {words[foot]}")
out["words"] = words; out["checks"] = chk
json.dump(out, open("nwt1_MUTATE.json" if MUT else "nwt1.json", "w"), indent=0, default=float)
ok = all(o for _, o in chk) and set(words.values()) == {"BOUND HOLDS"}
say(f"checks {sum(o for _, o in chk)}/{len(chk)}; word {words}"); sys.exit(0 if ok else 1)

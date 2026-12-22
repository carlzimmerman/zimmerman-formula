#!/usr/bin/env python3
"""NWT1N: independent check of the proof and the numbers in the note media_response_bound_2026.tex.

Shares no code with ../NWT1_response_bound/nwt1.py. Reads that lane's nwt1.json only to compare, after its own numbers exist.
Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; the two a0 footings are kept apart.
NWT1N_MUTATE=1 replaces the band weight by a flat one and drops the factor l from the band edge: must exit 1.
"""
import json, os, sys
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.linalg import solve_banded

MUT = os.environ.get("NWT1N_MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
G, MSUN, KPC, GYR = 6.6743e-11, 1.98847e30, 3.0856776e19, 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MEAN = 5.41 * 0.0224 * 1.87834e-26                      # kg/m^3, cold dark energy today
out, chk = {}, []
def say(*a): print(*a, flush=True)
def check(name, ok, val=""):
    chk.append((name, bool(ok))); say(f"  [{'PASS' if ok else 'FAIL'}] {name} {val}")
rng = np.random.default_rng(20261221)

say("== 1. Step 3 of the proof: the weighted band average, at a finite switch-on rate ==")
n = 6000; th = np.pi*np.arange(1, n+1)/(n+1); xq = np.cos(th)
wq = 2/(n+1)*np.sin(th)**2                              # Gauss rule for (2/pi) sqrt(1-x^2)
if MUT: wq = np.sin(th)*np.pi/(n+1)/2                   # flat weight 1/2 on [-1,1]
def avg(s, h): return np.sum(wq/(s*s-(xq+1j*h)**2)).real
def kern(s, h):                                         # 4 b^2/(1+b^2), b = |q|, q + 1/q = 2(s + i h)
    Z = s+1j*h; r = np.sqrt(Z-1+0j)*np.sqrt(Z+1+0j); q = Z-r; b = np.abs(q); b = np.where(b > 1, 1/b, b); return 4*b*b/(1+b*b)
pts = [(10**rng.uniform(-2, 1), 10**rng.uniform(-1.7, .7)) for _ in range(4000)]
e = max(abs(avg(s, h)-kern(s, h)) for s, h in pts)
check("average of 1/(s^2-(x+ih)^2) equals 4b^2/(1+b^2) at 4000 random (s,h)", e < 1e-9, f"largest difference {e:.1e}")
S = 10**rng.uniform(-4, 4, 400000); H = 10**rng.uniform(-6, 3, 400000); K = kern(S, H)
check("0 < 4b^2/(1+b^2) < 2 at 400000 random (s,h)", K.min() > 0 and K.max() < 2, f"largest {K.max():.7f}")
check("small-h limit: 2 inside the band, 2(s-sqrt(s^2-1))/s outside",
      max(abs(kern(s, 1e-9)-2) for s in (.05, .5, .95)) < 1e-6 and max(abs(kern(s, 1e-9)-2*(s-np.sqrt(s*s-1))/s) for s in (1.05, 2, 10)) < 1e-6)

say("== 2. Step 4: the constant 2 is reached ==")
m = 20000; tq = (np.arange(m)+.5)*np.pi/2/m; Oq = np.cos(tq); mu = 2/np.pi*Oq**2*np.pi/2/m      # 2 O^2/(pi sqrt(1-O^2)) dO
chi = lambda z: np.sum(mu/(Oq**2-z*z)); cl = lambda z: 1-z/(np.sqrt(z-1+0j)*np.sqrt(z+1+0j))
check("total weight of the extremal spectrum is 1/2", abs(mu.sum()-.5) < 1e-9, f"{mu.sum():.9f}")
e = max(abs(chi(x+.01j)-cl(x+.01j)) for x in np.linspace(.02, 1.5, 40)); check("its response is 1 - z/sqrt(z^2-1)", e < 1e-6, f"{e:.1e}")
direct = [np.sum(wq*cl(xq+1j*h).real)/(2*.5) for h in (1e-1, 1e-2)]          # by averaging the response over the band
r = [np.sum(mu*kern(Oq, h))/(2*.5) for h in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5)]      # by summing the exact kernel over the spectrum
check("the two ways of averaging agree", max(abs(a-b) for a, b in zip(direct, r)) < 1e-6, f"{max(abs(a-b) for a, b in zip(direct, r)):.1e}")
check("band average / limit rises to 1 as the switch-on rate falls", all(a < b for a, b in zip(r, r[1:])) and .999 < r[-1] < 1, " ".join(f"{v:.5f}" for v in r)); out["extremal"] = r

say("== 3. Random passive media: the average against 2 S/W0^2 ==")
worst = 0.
for _ in range(20000):
    k = rng.integers(1, 7); Om = 10**rng.uniform(-3, 1.5, k); s = 10**rng.uniform(-3, 0, k); h = 10**rng.uniform(-3, .5)
    worst = max(worst, np.sum(s*kern(Om, h))/(2*s.sum()))
check("20000 random sets of oscillators, random rate: never above the limit", worst < 1, f"largest/limit {worst:.4f}"); out["random_max"] = worst
# damped media, response written directly (no oscillator representation used)
worst2 = 0.
for _ in range(3000):
    k = rng.integers(1, 5); Om = 10**rng.uniform(-1.5, 1, k); g = Om*10**rng.uniform(-2, 1, k); s = rng.uniform(0, 1, k); h = 10**rng.uniform(-2, 0)
    z = xq+1j*h; c = (s[:, None]/(Om[:, None]**2-z[None]**2-1j*g[:, None]*z[None])).sum(0).real; worst2 = max(worst2, np.sum(wq*c)/(2*s.sum()))
check("3000 random damped media, response used directly: never above the limit", worst2 < 1, f"largest/limit {worst2:.4f}"); out["damped_max"] = worst2

say("== 4. Not passive, but stable: a mode held on a hill by a workless v x B force ==")
# x (unit mass, spring a2) coupled by c to q1; (q1,q2) sit on a hill of curvature -K and feel a force B(v2,-v1). Probe acts on x: S = 1.
gyro = {}
for K0 in (100., 1000.):
    for sg in (.8, .9, .95):
        a2, c2, B2 = 1-2*sg, sg*sg*K0, K0*K0
        g1 = lambda z: (-K0-z*z)/((-K0-z*z)**2-B2*z*z)
        ch = lambda z: 1/(a2-z*z-c2*g1(z))
        # characteristic polynomial in V = z^2: (a2-V)((K0+V)^2-B2 V) + c2 (K0+V)
        P = np.polymul([-1, a2], [1, 2*K0-B2, K0*K0]); P = np.polyadd(P, [c2, c2*K0]); V = np.roots(P)
        num = np.poly1d([1, 2*K0-B2, K0*K0]); wt = [float(-(num(v)/np.polyval(np.polyder(P), v)).real) for v in V]
        stable = np.all(abs(V.imag) < 1e-9*abs(V)) and np.all(V.real > 0)
        w = np.linspace(0, 1, 200001)[1:]; cr = ch(w+0j).real; c0 = ch(1e-9+0j).real; bad = np.where(cr < c0*(1-1e-12))[0]
        W0 = w[bad[0]] if bad.size else 1.; ratio = c0*W0**2/2; gyro[f"{K0:.0f}/{sg}"] = ratio
        say(f"  K = B = {K0:5.0f} coupling {sg:.2f}: weights {np.round(sorted(wt), 2)} sum {sum(wt):.6f}, all frequencies real: {stable}, chi(0) W0^2/(2S) = {ratio:.2f}")
        if not (stable and abs(sum(wt)-1) < 1e-6 and min(wt) < 0): check("gyroscopic model is stable, S = 1, one weight negative", False)
check("stability without passivity beats the bound (ratio above 1 in all six cases)", min(gyro.values()) > 1); out["gyro"] = gyro

say("== 5. A textbook self-gravitating body: the uniform liquid globe ==")
# f = r^l Y_lm, S_f = l rho R^(2l+1); one mode, w^2 = (8 pi G rho/3) l(l-1)/(2l+1) (Kelvin 1863). Units pi G rho = R = 1.
love = []
for l in range(2, 11):
    w2 = Fr(8, 3)*Fr(l*(l-1), 2*l+1); chi0 = Fr(l)/w2; k_l = 4*chi0/(2*l+1); love.append(k_l == Fr(3, 2*(l-1)))
check("gap bound met with equality: S_f/w^2 gives the Love number 3/(2(l-1)), l = 2 to 10, exact", all(love))

say("== 6. The law's static response, by a logarithmic-derivative (Riccati) solution ==")
def law(t):                                            # t = ln(r/r_M), r_M = sqrt(G M/a0); law gN = g^2/(a0+g), y = g/a0
    yN = np.exp(-2*t); y = yN/2+np.sqrt(yN*yN/4+yN); dy = -2*yN*(1+y)**2/(y*y+2*y)      # dy/dt, from yN = y^2/(1+y)
    Mr, Mt = (y*y+2*y)/(1+y)**2, y/(1+y); dMr = 2/(1+y)**3*dy
    return yN, y, Mr, Mt, dMr/Mr
def nu_l(l, R, M, a0):
    t0 = np.log(R*KPC/np.sqrt(G*M*MSUN/a0)); al = np.sqrt(l*(l+1)/2)
    f = lambda t, p: [l*(l+1)*law(t)[3]/law(t)[2]-p[0]-p[0]**2-p[0]*law(t)[4]]
    pin = solve_ivp(f, (t0-9, t0), [l], rtol=1e-10, atol=1e-12, method="LSODA").y[0, -1]
    pout = solve_ivp(f, (t0+12, t0), [-al], rtol=1e-10, atol=1e-12, method="LSODA").y[0, -1]
    return (2*l+1)/(law(t0)[2]*(pin-pout)), law(t0)[1]
def rho_halo(r, M, a0):                                # density whose Newtonian pull is g - gN
    t = np.log(r*KPC/np.sqrt(G*M*MSUN/a0)); yN, y, *_ = law(t); dy = -2*yN*(1+y)**2/(y*y+2*y)
    return a0*(2*(y-yN)+dy+2*yN)/(r*KPC)/(4*np.pi*G)
def halo_mean(l, R, M, a0):                            # mean of rho_halo with weight |grad f|^2, f = (r/R)^l, (r/R)^-(l+1)
    a = quad(lambda u: rho_halo(R*u, M, a0)*l*(2*l+1)*u**(2*l), 0, 1, epsrel=1e-9)[0]
    b = quad(lambda v: rho_halo(R/v, M, a0)*(l+1)*(2*l+1)*v**(2*l), 0, 1, epsrel=1e-9)[0]     # u = 1/v
    return (a+b)/(2*l+1)
EDGE = (lambda l: 1) if MUT else (lambda l: l)
cells, EPS = [], .1
for foot, a0 in A0.items():
    for lm in (9.4, 10.45, 11.5):
        for R in (10., 30., 100.):
            nu, y = nu_l(2, R, 10**lm, a0); hm = halo_mean(2, R, 10**lm, a0)
            for w in (100., 200., 600.):
                need = (nu-1)*(EDGE(2)*w*1e3/(R*KPC))**2/(8*np.pi*G)
                cells.append(dict(foot=foot, logM=lm, r=R, w=w, nu=nu, y=y, short=(1-EPS)*need/MEAN, short05=.5*need/MEAN, B=(1-EPS)*need/hm,
                                  wmax=w/np.sqrt((1-EPS)*need/hm), wmean=w/np.sqrt((1-EPS)*need/MEAN), vN=np.sqrt(G*10**lm*MSUN/(R*KPC))/1e3))
out["cells"] = cells
lane = {(t["foot"], t["logM"], t["r"], t["w"]): t for t in json.load(open(os.path.join(HERE, "../NWT1_response_bound/nwt1.json")))["table"] if t["l"] == 2}
d = {k: max(abs(c[a]/lane[(c["foot"], c["logM"], c["r"], c["w"])][b]-1) for c in cells) for k, a, b in
     (("nu", "nu", "nu_l"), ("need", "short", "short_mean"), ("halo factor", "B", "B_halo"), ("largest speed", "wmax", "wmax_halo"))}
say("  largest relative difference from the lane's table, 54 cells: "+", ".join(f"{k} {v:.4f}" for k, v in d.items())); out["lane_diff"] = d
sg = [lane[(c["foot"], c["logM"], c["r"], c["w"])]["short_mean"]/c["short"]-1 for c in cells]
say(f"  lane's needed density minus this one, relative: {min(sg):+.4f} to {max(sg):+.4f} (the lane differentiates across the shell's kink on its grid)"); out["lane_need_signed"] = [min(sg), max(sg)]
check("own solution agrees with the lane's table to 3 per cent in all 54 cells", len(cells) == 54 and max(d.values()) < .03)
yy = 1e-4; al = np.sqrt(3); t0 = -np.log(yy); deep = nu_l(2, np.exp(t0)*np.sqrt(G*1e10*MSUN/A0["canonical"])/KPC, 1e10, A0["canonical"])
check("weak-field limit nu_l -> (2l+1)/(4 sqrt(l(l+1)/2) y)", abs(deep[0]*4*al*deep[1]/5-1) < 1e-3, f"{deep[0]*4*al*deep[1]/5:.5f}")

say("== 7. Headline numbers, footings apart ==")
head = {}
for foot in A0:
    C = [c for c in cells if c["foot"] == foot]; s = min(C, key=lambda c: c["short"]); s05 = min(C, key=lambda c: c["short05"])
    vr = [c["wmax"]/c["vN"] for c in C]
    head[foot] = dict(short=s["short"], short05=s05["short05"], cell=[s["logM"], s["r"], s["w"]], wmean=s["wmean"], vmin=min(vr), vmax=max(vr), halo=s["short"]/s["B"])
    say(f"  {foot}: smallest shortfall {s['short']:.3g} (keep 90 per cent), {s05['short05']:.3g} (keep half) at log M {s['logM']}, {s['r']:.0f} kpc, {s['w']:.0f} km/s;"
        f" a medium at the mean density follows only below {s['wmean']:.2f} km/s there; own halo at rest: {min(vr):.2f} to {max(vr):.2f} sqrt(G M/r); that halo averages {s['short']/s['B']:.0f} times the mean")
    check(f"{foot}: smallest shortfall is at log M 11.5, 100 kpc, 100 km/s", head[foot]["cell"] == [11.5, 100., 100.])
tg = 1/np.sqrt(4*np.pi*G*MEAN)/GYR; tx = 100*KPC/(EDGE(2)*1e5)/GYR; head["t_grav_Gyr"], head["t_cross_Gyr"] = tg, tx
c = [c for c in cells if c["foot"] == "canonical" and c["logM"] == 11.5 and c["r"] == 100. and c["w"] == 100.][0]
say(f"  mean density {MEAN:.4g} kg/m^3; 1/sqrt(4 pi G rho_mean) = {tg:.1f} Gyr; r/(l w) at that cell = {tx:.2f} Gyr; (1-eps)(nu-1)/2 (t_grav/t_cross)^2 = {.45*(c['nu']-1)*(tg/tx)**2:.4g}")
check("time reading gives the same shortfall", abs(.45*(c["nu"]-1)*(tg/tx)**2/c["short"]-1) < 1e-9)
out["head"] = head

say("== 8. A 1 kpc satellite at 200 km/s in a log M 11.5 host, plane-wave form ==")
sat, S = [], {"logM": 11.5, "size_kpc": 1., "w": 200., "r": [30., 100.]}; out["sat_in"] = S          # the lane's inputs; trace_numbers.py ties the note's sentence to them
for foot, a0 in A0.items():
    for R in S["r"]:
        y = law(np.log(R*KPC/np.sqrt(G*10**S["logM"]*MSUN/a0))); v = [(1-EPS)*(1/M-1)*(S["w"]*1e3/(S["size_kpc"]*KPC))**2/(8*np.pi*G)/rho_halo(R, 10**S["logM"], a0) for M in (y[2], y[3])]
        sat.append([foot, R]+v); say(f"  {foot:9s} {R:4.0f} kpc: {v[0]:.3g} (radial) to {v[1]:.3g} (transverse) times the host halo there")
out["sat"] = sat
ls = json.load(open(os.path.join(HERE, "../NWT1_response_bound/nwt1.json")))["sat"]
check("satellite factors agree with the lane to 3 per cent", all(abs(a/b[3]-1) < .03 for a, b in zip([v for s in sat for v in s[2:]], ls)))

say("== 9. The QUMOND form of the same law ==")
# Its response is explicit: extra pull = [int grad f.(N-1).grad f]/int|grad f|^2, N = 1/M at the same background. A variational inequality
# gives nu(AQUAL) <= nu(QUMOND): int grad p.M.grad p = max over gradients of 2 int grad f.v - int v.M.v <= the maximum over all fields v.
def nu_q(l, R, M, a0):
    t0 = np.log(R*KPC/np.sqrt(G*M*MSUN/a0)); N = (lambda t: law(t)[2:4]) if MUT else (lambda t: tuple(1/m for m in law(t)[2:4]))
    a = quad(lambda s: np.exp((2*l+1)*s)*(l*l*N(t0+s)[0]+l*(l+1)*N(t0+s)[1]), -12, 0, epsrel=1e-10)[0]
    b = quad(lambda s: np.exp(-(2*l+1)*s)*((l+1)**2*N(t0+s)[0]+l*(l+1)*N(t0+s)[1]), 0, 12, epsrel=1e-10)[0]
    return (a+b)/(2*l+1)
qr = {}
for c in cells:
    if c["w"] == 100.: q = nu_q(2, c["r"], 10**c["logM"], A0[c["foot"]]); qr[f"{c['foot']}/{c['logM']}/{c['r']:.0f}"] = (q-1)/(c["nu"]-1)
say(f"  extra pull asked for, QUMOND over AQUAL, 18 cells: {min(qr.values()):.4f} to {max(qr.values()):.4f}"); out["qumond"] = [min(qr.values()), max(qr.values())]
check("the QUMOND form asks for at least as much in every cell", len(qr) == 18 and min(qr.values()) > 1)

say("== 10. A lumpy, self-gravitating medium in space, driven in time (Theorem 1 and eq. 5 end to end) ==")
# N unequal masses in a ball, each on a spring of its own, tied by random springs, and pulling on each other by softened gravity. A visible mass
# among them switches its pull on as exp(eta t) cos(omega t); leapfrog gives the motion. In-step response = -delta F at t = 0. No response function used.
def lump(rg, N=30, both=False):
    while True:
        m = 10**rg.uniform(-1, 1, N); m /= m.sum(); X = rg.normal(size=(N, 3)); X *= (rg.uniform(size=N)**(1/3)/np.linalg.norm(X, axis=1))[:, None]
        K0 = np.diag(np.repeat(m*rg.uniform(.4, 1.6, N)**2, 3)); Kg = np.zeros((3*N, 3*N)); g, soft = rg.uniform(.2, .8), .3; c = rg.choice([-1., 1.], N) if both else np.ones(N)      # gravitational charge / inertial mass
        for i in range(N):
            for j in range(i):
                d = X[i]-X[j]; r2 = d@d+soft**2; H = g*c[i]*c[j]*m[i]*m[j]*(np.eye(3)/r2**1.5-3*np.outer(d, d)/r2**2.5)          # Hessian of -g m m'/sqrt(r^2+soft^2)
                T = .3*m[i]*m[j]*np.outer(d, d)/(d@d)*(rg.uniform() < .3)
                for A, Q in ((Kg, H), (K0, T)):
                    a, b = slice(3*i, 3*i+3), slice(3*j, 3*j+3); A[a, a] += Q; A[b, b] += Q; A[a, b] -= Q; A[b, a] -= Q
        mm = np.repeat(m, 3); w2 = np.linalg.eigvalsh((K0+Kg)/np.sqrt(np.outer(mm, mm)))
        if w2[0] > .01: break                                                                                     # stable draws only
    P = rg.normal(size=3); P *= rg.uniform(0, .6)/np.linalg.norm(P); D = X-P; gf = D/(np.sum(D*D, axis=1)+.09)[:, None]**1.5    # grad of -1/sqrt(d^2+.09)
    return m, mm, K0, Kg, (gf*c[:, None]).ravel(), np.sqrt(w2[-1])
def drive(mm, K, gf, W0, eta, wtop, nx=60):
    th = np.pi*(np.arange(nx)+.5)/(2*nx); om = W0*np.cos(th); wt = 2/nx*np.sin(th)**2                              # (2/pi) sqrt(1-x^2) dx on [-1,1], even in x
    dt = .05/max(wtop, W0); n = int(9/eta/dt); A = K/mm[:, None]; x = np.zeros((len(mm), nx)); v = np.zeros_like(x); t = -n*dt
    acc = lambda x, t: -A@x-gf[:, None]*(np.exp(eta*t)*np.cos(om*t))
    a = -gf[:, None]*(np.exp(eta*t)*np.cos(om*t))
    with np.errstate(all="ignore"):                    # this BLAS raises false floating-point flags in matmul; the finite check below is the real one
        for _ in range(n): v += .5*dt*a; x += dt*v; t += dt; a = acc(x, t); v += .5*dt*a
    assert np.isfinite(x).all() and np.isfinite(v).all()
    return om, wt, -np.einsum("i,ij->j", mm*gf, x)
rg = np.random.default_rng(1010); R = []; boost = []; worst = []
for d in range(6):
    m, mm, K0, Kg, gf, wtop = lump(rg); Sf = np.sum(mm*gf**2)*(.5 if MUT else 1); b = mm*gf
    boost.append((b@np.linalg.solve(K0+Kg, b))/(b@np.linalg.solve(K0, b)))
    for W0 in (.6, 1.2, 1.15*wtop):
        om, wt, re = drive(mm, K0+Kg, gf, W0, .05*W0, wtop); R.append(wt@re/(2*Sf/W0**2))
        z = om+1j*.05*W0; ex = np.array([(b@np.linalg.solve(K0+Kg-q*q*np.diag(mm), b)).real for q in z]); worst.append(np.max(np.abs(re-ex))/np.max(np.abs(ex)))
R = np.array(R).reshape(6, 3)
say(f"  6 stable lumps x 3 bands: band average over 2 S_f/W0^2 = {R.min():.3f} to {R.max():.3f}; with the band above every mode {R[:, 2].min():.3f} to {R[:, 2].max():.3f}")
say(f"  own gravity changes the static response by factors {min(boost):.2f} to {max(boost):.2f}; motion against linear algebra: worst difference {max(worst):.1e}")
out["lump"] = dict(n=6, masses=30, boost=[min(boost), max(boost)], ratio=[R.min(), R.max()])
check("no lump beats the bound; it is nearly reached when the band covers every mode", R.max() < 1 and R[:, 2].min() > .85)
check("own gravity matters in the test, and the motion agrees with linear algebra to 0.2 per cent", max(boost) > 2 and max(worst) < 2e-3)

say("== 11. Other pattern orders at the mean density (keep 90 per cent, 100 km/s): the headline is for l = 2 only ==")
ords = {}
for foot, a0 in A0.items():
    for l in (1, 2, 3, 4):
        v = {(M, R): (1-EPS)*(nu_l(l, R, 10**M, a0)[0]-1)*(EDGE(l)*1e5/(R*KPC))**2/(8*np.pi*G)/MEAN for M in (9.4, 10.45, 11.5) for R in (10., 30., 100.)}
        ords[f"{foot}/{l}"] = min(v.values())
    o = [ords[f"{foot}/{l}"] for l in (1, 2, 3, 4)]; say(f"  {foot:9s} smallest shortfall for l = 1, 2, 3, 4: " + ", ".join(f"{x:.4g}" for x in o) + f";  l = 1 over l = 2: {o[0]/o[1]:.3f}")
    check(f"{foot}: l = 2 reproduces the headline, l = 1 needs 3 to 5 times less, higher orders more", abs(o[1]/head[foot]["short"]-1) < 1e-9 and 3 < o[1]/o[0] < 5 and o[1] < o[2] < o[3])
out["orders"] = ords
def nu_fd(l, R, M, a0, n=40001, L=14.):                # third solver: finite differences, d/dt(e^t Mr dp/dt) - l(l+1) e^t Mt p = -delta(t), t = ln(r/R)
    t = np.linspace(-L, L, n); h = t[1]-t[0]; t0 = np.log(R*KPC/np.sqrt(G*M*MSUN/a0)); tm = t[:-1]+h/2
    up = np.exp(tm)*law(t0+tm)[2]/h; d = l*(l+1)*np.exp(t)*law(t0+t)[3]*h; d[:-1] += up; d[1:] += up; d[0] += 1e30; d[-1] += 1e30
    ab = np.zeros((3, n)); ab[0, 1:] = -up; ab[1] = d; ab[2, :-1] = -up; b = np.zeros(n); b[n//2] = 1.
    return solve_banded((1, 1), ab, b)[n//2]*(2*l+1)
fd = {f"{foot}/{l}": .9*(nu_fd(l, 100., 10**11.5, a0)-1)*(EDGE(l)*1e5/(100*KPC))**2/(8*np.pi*G)/MEAN for foot, a0 in A0.items() for l in (1, 2)}
say("  the same by finite differences (log M 11.5, 100 kpc): " + ", ".join(f"{k} {v:.4g}" for k, v in fd.items()))
check("the finite-difference solver gives the l = 1 and l = 2 values to 0.1 per cent", max(abs(v/ords[k]-1) for k, v in fd.items()) < 1e-3)
f18 = max(abs((nu_fd(2, c["r"], 10**c["logM"], A0[c["foot"]])-1)/(c["nu"]-1)-1) for c in cells if c["w"] == 100.)
check("the finite-difference solver gives nu - 1 in all 18 cells of the note's Table 1", f18 < 1e-4, f"largest relative difference {f18:.1e}")

say("== 12. A looser demand: only the plain average over directions has to keep its share (uniform isotropic medium) ==")
# flat average of 1/(s^2-(x+ih)^2) over x in [-1,1] is ln|(s+1+ih)/(s-1+ih)|/(2s); its largest value replaces the constant 2
flat = lambda s, h: np.log(np.abs((s+1+1j*h)/(s-1+1j*h)))/(2*s)
e = max(abs(2*quad(lambda x: (1/(s*s-(x+1j*h)**2)).real, 0, 1, points=[min(s, 1)*.999], limit=2000, epsabs=1e-12, epsrel=1e-12)[0]/2-flat(s, h)) for s in (.3, .98, 1., 1.4) for h in (1e-1, 1e-2, 1e-3))
Kf = {h: float(flat(np.linspace(.2, 2, 180001), h).max()) for h in (.1, .036, .01, .001)}
say("  largest value: " + ", ".join(f"{k:.3f} at eta = {h:g} W0 (ln(2 W0/eta)/2 = {np.log(2/h)/2:.3f})" for h, k in Kf.items()))
check("closed form equals direct quadrature, and the largest value is ln(2 W0/eta)/2 to 2 per cent", e < 1e-8 and all(abs(k/(np.log(2/h)/2)-1) < .02 for h, k in Kf.items()), f"largest difference {e:.1e}")
out["flat"] = dict(K=Kf[.001], ratio=Kf[.001]/2)

say("== 13. Media with both signs of gravitational charge (positive inertia): the bound holds with their total inertial density ==")
# uniform two-species plasma of Blanchet 2007, eqs. 25-29: one Fourier mode, displacements x+ and x-, own gravity kept, internal force -(w2/2)(x+ - x-)
rg = np.random.default_rng(1313); e = [0, 0]
for _ in range(2000):
    m, n, k = rg.uniform(.2, 3, 3); sus = rg.uniform(.02, .98); w2 = 8*np.pi*m*n/sus; z = rg.uniform(0, 3)*np.sqrt(w2)+1j*rg.uniform(.01, 1); a = w2/2-4*np.pi*m*n     # G = 1
    xp, xm = np.linalg.solve(np.array([[a-z*z, -a], [-a, a-z*z]]), np.array([-1j*k, 1j*k])); resp = 1j*k*m*n*(xp-xm)                                                    # to phi = exp(ikx)
    wL2 = w2*(1-sus); e = [max(e[0], abs(resp*(wL2-z*z)/(2*m*n*k*k*(.5 if MUT else 1))-1)), max(e[1], abs((1/(1-sus)-1)*wL2/(4*np.pi)/(2*m*n)-1))]
check("two-species plasma: response = S/(wL^2 - z^2), S from the total inertial density, at 2000 random points", e[0] < 1e-10, f"{e[0]:.1e}")
check("its plasma-frequency formula is the constant-1 case with equality: (nu-1) wL^2/(4 pi G) = total inertial density", e[1] < 1e-10, f"{e[1]:.1e}")
rg = np.random.default_rng(1314); R2 = []
for d in range(3):
    m, mm, K0, Kg, gf, wtop = lump(rg, both=True); Sf = np.sum(mm*gf**2)*(.5 if MUT else 1)
    for W0 in (.6, 1.15*wtop):
        om, wt, re = drive(mm, K0+Kg, gf, W0, .05*W0, wtop); R2.append(wt@re/(2*Sf/W0**2))
R2 = np.array(R2).reshape(3, 2); say(f"  3 stable lumps of 30 masses with random signs x 2 bands: band average over 2 S_f/W0^2 = {R2.min():.3f} to {R2.max():.3f}")
check("no two-sign lump beats the bound; it is nearly reached when the band covers every mode", R2.max() < 1 and R2[:, 1].min() > .85); out["two_sign"] = [R2.min(), R2.max()]

# The conserved fluid of khronon theories (Domiriganji 2026): omega0^2 = 4 pi G rho/chi (eq. 29), response over static response 1/(1 - i w tau - w^2/omega0^2) (eq. 35)
rk, nk = np.random.default_rng(29), 20001; jk = np.arange(1, nk+1)*np.pi/(nk+1); xk, wk = np.cos(jk), 2/(nk+1)*np.sin(jk)**2; kh, ke = 0., 0.
for _ in range(2000):
    rho, chi = 10**rk.uniform(-2, 2, 2); w0 = np.sqrt(rho/chi); tau = 10**rk.uniform(-3, 3)/w0*(rk.random() < .8); W = w0*10**rk.uniform(-1.5, 1.5); z = W*xk+1j*W*10**rk.uniform(-2, 0)   # 4 pi G = 1
    kh = max(kh, (wk*(chi/(1-1j*z*tau-z*z/w0**2)).real).sum()/((1+MUT*-.6)*2*rho/W**2)); y = 1e7*max(w0, tau*w0*w0); ke = max(ke, abs(y*y*chi/(1+y*tau+y*y/w0**2)/rho-1))   # at a high imaginary frequency y^2 times the response must give the density: the sum rule of Step 1
check("the khronon fluid of Domiriganji 2026 obeys the sum rule of Step 1, and its band average never beats the bound (2000 random cases)", ke < 1e-6 and .9 < kh < 1, f"sum rule off by {ke:.0e}, largest band average / limit {kh:.4f}"); out["khronon"] = kh

# The same fluid in AQUAL form, from its linearised equations, with an expansion term of strength L (Procaccia 2026, sections 2 and 5). 4 pi G = 1; unknowns: density, flow potential, Xi
def aqual(r0, mu, L, w, k): return -np.linalg.solve(np.array([[-1j*w, r0*k*k+L*k**4, 0], [1, 0, (1-mu)*k*k], [k**-2, -1j*w, 1]], complex), np.array([0, 0, 1], complex))[0].real/k**2
e1, m2 = 0., 9e9
for _ in range(2000):
    mu, (r0, L, k) = rk.uniform(.05, .95), 10**rk.uniform(-1, 1, 3); nu1 = (1-mu)/mu; w1 = np.sqrt(r0*(1+.3*MUT)/nu1); w = w1*rk.uniform(0, .95)
    e1 = max(e1, abs(aqual(r0, mu, 0., w, k)*(1-w*w/w1**2)/nu1-1)); m2 = min(m2, aqual(0., mu, L, k*np.sqrt(L/nu1)*rk.uniform(0, .95)*(1+2*MUT), k)/nu1)
check("the khronon fluid in AQUAL form, solved from its equations, is the constant-1 case with equality (2000 random cases)", e1 < 1e-9, f"{e1:.0e}")
check("with an expansion term, a fluid of zero density keeps at least the whole static pull below its wave speed: P3 is needed (2000 random cases)", m2 > 1-1e-9, f"smallest pull / static pull {m2:.4f}")

say("== 14. Scalings stated in words in the note ==")
S = {(c["foot"], c["logM"], c["r"]): c["short"] for c in cells if c["w"] == 100.}; words = {}
for foot in A0:
    pr = np.log(S[foot, 9.4, 100.]/S[foot, 9.4, 30.])/np.log(100/30); pM = np.log10(S[foot, 10.45, 100.]/S[foot, 9.4, 100.])/1.05
    pl = [ords[f"{foot}/{l}"]/ords[f"{foot}/2"]/(l*l/4) for l in (1, 3, 4)]; words[foot] = [pr, pM]+pl
    say(f"  {foot:9s} weak field: need grows as r^{pr:.3f}, M_b^{pM:.3f}; order l against (l/2)^2: " + ", ".join(f"l = {l} {v:.3f}" for l, v in zip((1, 3, 4), pl)))
check("weak field: about 1/r and M_b^(-1/2); orders within 10 per cent of l^2", all(abs(v[0]+1) < .05 and abs(v[1]+.5) < .03 and max(abs(x-1) for x in v[2:]) < .1 for v in words.values()))
edge = 2*100/100.; H0 = 67.4/1000                       # km/s/kpc: slowest band edge of the table (l = 2, 100 km/s, 100 kpc), and the expansion rate
check("the expansion rate is below 4 per cent of the slowest band edge", H0/edge < .04, f"{H0/edge:.4f}"); out["words"] = words

out["checks"] = chk; out["mean"] = MEAN
sfx = "_MUTATE" if MUT else ""
json.dump(out, open(os.path.join(HERE, f"nwt1n_check{sfx}.json"), "w"), indent=0, default=float)
ok = all(o for _, o in chk); say(f"checks {sum(o for _, o in chk)}/{len(chk)}; exit {0 if ok else 1}"); sys.exit(0 if ok else 1)

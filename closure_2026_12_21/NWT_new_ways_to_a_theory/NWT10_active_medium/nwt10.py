#!/usr/bin/env python3
"""NWT10: how far can a non-passive medium beat NWT1's bound, what drives it, and does the mass argument close the rest?
See CANDIDATES.md. Information only. MUTATE=1 multiplies the cosmic mean density by 1e6 (must exit 1 and change the word)."""
import json, os, sys
import numpy as np, mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
mp.mp.dps = 60
MUT = os.environ.get("MUTATE") == "1"
G, MSUN, KPC, C, GYR = 6.6743e-11, 1.98847e30, 3.0856776e19, 2.99792458e8, 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LOGM, RS, WS, L = (9.4, 10.45, 11.5), (10., 30., 100.), (100., 200., 600.), 2
RHO0 = 5.41*0.0224*1.87834e-26; RHOBAR = RHO0*(1e6 if MUT else 1)
H0, OM, TAGE, SUPPLY = 67.4e3/(1e3*KPC), 0.315, 13.8*GYR, 59.5
out, chk = {}, []
def say(*a): print(*a, flush=True)
def check(n, ok, v=""): chk.append((n, bool(ok))); say(f"  [{'PASS' if ok else 'FAIL'}] {n} {v}")
G2 = lambda V: 2. if V <= 1 else 2*(1-np.sqrt((V-1)/V))        # band kernel, V = O^2/W0^2

say("== S1. T1, T2: random stable gyroscopic systems ==")
rng = np.random.default_rng(10); nst = nneg = nK = 0; vT1 = vT2 = vS = 0; topP = topN = 0; topneg = 0
for it in range(60000):
    n = 3 if it % 2 else 4
    A = rng.normal(size=(n, n)); Q, _ = np.linalg.qr(A)
    ev = 10**rng.uniform(-2, 1, n)*np.where(rng.random(n) < (.5 if it % 5 else 0), -1, 1)
    K = Q@np.diag(ev)@Q.T; B = rng.normal(size=(n, n)); B = (B-B.T); B *= 10**rng.uniform(-1, 1.3)/np.linalg.norm(B, 2)
    if np.linalg.det(K) <= 0: continue
    lam, X = np.linalg.eig(np.block([[np.zeros((n, n)), np.eye(n)], [-K, B]]))
    if abs(lam.real).max() > 1e-8*max(1, abs(lam).max()): continue
    nst += 1; b = np.linalg.norm(B, 2); e = np.zeros(n); e[0] = 1; O, s = [], []
    for i in np.where(lam.imag < 0)[0]:                         # time dependence exp(-i O t)
        q = X[:n, i]; q = q/np.linalg.norm(q); o = -lam[i].imag; a = (q.conj()@(1j*B)@q).real
        O.append(o); s.append(2*o*abs(q[0])**2/(2*o-a))
    O, s = np.array(O), np.array(s); c0 = np.linalg.inv(K)[0, 0]
    if len(O) != n or abs(s.sum()-1) > 1e-5 or abs((s/O**2).sum()-c0) > 1e-4*max(1, abs(c0)): vS += 1; continue
    neg = s < -1e-9; nneg += neg.any()
    if neg.any(): topneg = max(topneg, (2*O[neg]/b).max())
    vT2 += (neg & (O > b/2*(1+1e-9))).any()
    if c0 <= 0: continue
    W0 = O.min(); g = np.linspace(0, W0*(1-1e-5), 300); keep = (s/(O**2-g[:, None]**2)).sum(1)
    bad = np.where(keep < .9*c0)[0]; W = g[bad[0]-1] if bad.size else W0
    if W <= 0: continue
    R = .9*c0*W*W/2; N = -s[neg & (O > W)].sum(); vT1 += R > (1+N)*(1+1e-6)
    if ev.min() > 0: topP = max(topP, R); nK += 1
    else: topN = max(topN, R)
say(f"  stable systems {nst} (skipped as ill-conditioned {vS}), with a negative weight {nneg}, with K > 0 {nK}; largest 2 O_neg/b = {topneg:.4f}")
check("T1: R <= 1 + N/S in every case", vT1 == 0, f"largest random gain {topN:.2f}")
check("T2: every negative weight sits below b/2", vT2 == 0 and nneg > 500)
check("C3: K > 0 never passes R = 1", topP <= 1, f"largest {topP:.3f}")

say("== S1. T3: gain against rate; W0 = 1, x = b/(2 W0) ==")
# D_eff(V) = a2 - V + sum c^2 (K+V)/((K+V)^2 - V B^2) [held hill pair] - sum d^2/(P-V) [ordinary spring]; linear in a2, c^2, d^2:
# put its zeros at chosen V_i >= 1, then verify signs and that every other root is real, positive and above 1.
def family(x, ks, Ps, Vs):
    B2 = mp.mpf(2*x)**2; hs = [B2*k for k in ks]
    g = lambda V, K: (K+V)/((K+V)**2-V*B2)
    M = mp.matrix(len(Vs), len(Vs)); r = mp.matrix(len(Vs), 1)
    for i, V in enumerate(Vs):
        row = [mp.mpf(1)]+[g(V, K) for K in hs]+[-1/(P-V) for P in Ps]
        for j, v in enumerate(row): M[i, j] = v
        r[i] = V
    try: z = mp.lu_solve(M, r)
    except ZeroDivisionError: return None
    if any(z[j] <= 0 for j in range(1, len(Vs))): return None
    k0 = z[0]+sum(z[1+j]/hs[j] for j in range(len(hs)))-sum(z[1+len(hs)+j]/Ps[j] for j in range(len(Ps)))
    if k0 <= 0: return None
    pm = lambda a, b: [sum(a[i]*b[k-i] for i in range(len(a)) if 0 <= k-i < len(b)) for k in range(len(a)+len(b)-1)]
    def add(a, b): m = max(len(a), len(b)); return [(a[i] if i < len(a) else 0)+(b[i] if i < len(b) else 0) for i in range(m)]
    dens = [[K*K, 2*K-B2, mp.mpf(1)] for K in hs]+[[P, mp.mpf(-1)] for P in Ps]
    nums = [[z[1+j]*hs[j], z[1+j]] for j in range(len(hs))]+[[-z[1+len(hs)+j]] for j in range(len(Ps))]
    full = [z[0], mp.mpf(-1)]
    for d in dens: full = pm(full, d)
    for i in range(len(dens)):
        t = nums[i]
        for j, d in enumerate(dens):
            if j != i: t = pm(t, d)
        full = add(full, t)
    rt = mp.polyroots(full[::-1], maxsteps=300, extraprec=300)
    if any(abs(mp.im(v)) > mp.mpf(10)**-25*abs(v) or mp.re(v) < 1-mp.mpf(10)**-20 for v in rt): return None
    De = lambda V: z[0]-V+sum(z[1+j]*g(V, hs[j]) for j in range(len(hs)))-sum(z[1+len(hs)+j]/(Ps[j]-V) for j in range(len(Ps)))
    if max(De(mp.mpf(i)/50) for i in range(50)) > k0/mp.mpf('.9'): return None
    return float(mp.mpf('.9')/(2*k0)), float(k0)
def best(x, n, tries):
    top = (0, None); r = np.random.default_rng(int(1000*x)+n)
    for _ in range(tries):
        k = r.uniform(.02, .2499); P = 10**r.uniform(.2, 2)*x**r.uniform(0, 1.5)
        a = 1+10**r.uniform(-3, -.3); b_ = a*(1+10**r.uniform(-3, -.3))
        f = family(x, [k], [P], [mp.mpf(1), mp.mpf(a), mp.mpf(b_)]) if n == 4 else family(x, [k], [], [mp.mpf(1), mp.mpf(a)])
        if f and f[0] > top[0]: top = (f[0], f[1])
    return top[0]
gain = {}
for x in (1.05, 2., 4., 10., 30., 100., 300., 1000.):
    gain[x] = (best(x, 3, 250), best(x, 4, 500)); say(f"  rate/W0 {x:7.2f}: best gain found, 3 coordinates {gain[x][0]:.3g}, 4 coordinates {gain[x][1]:.3g}")
out["gain"] = {str(k): v for k, v in gain.items()}
s3 = np.log(gain[1000.][0]/gain[100.][0])/np.log(10); s4 = np.log(max(gain[1000.][1], 1e-9)/max(gain[100.][1], 1e-9))/np.log(10)
say(f"  slope of log gain in log rate, 100 to 1000: {s3:.2f} (3 coordinates), {s4:.2f} (4 coordinates)")
check("T3: the gain has no ceiling (3 coordinates, about rate^2)", abs(s3-2) < .2)
def chiR(V, a2, c, K, B): D = -K-V; return 1/(a2-V-c*c*D/(D*D-V*B*B))
rev = []
for K in (100., 1000.):
    for s in (.8, .9, .95):
        c = s*np.sqrt(K); a2 = {.8: -.6, .9: -.8, .95: -.9}[s]; c0 = chiR(0, a2, c, K, K)
        P = np.poly1d([-1, a2]); D = np.poly1d([-1, -K]); Q = D*D-np.poly1d([K*K, 0]); rt = (P*Q-c*c*D).roots
        rev.append(c0*min(rt.real)/2)
check("C2: NWT1R's six ratios", np.allclose(rev, (2.03, 3.69, 6.47, 2.33, 4.53, 8.69), rtol=.01), np.round(rev, 2))

say("== S2, S3. Needed gain, rate and drivers ==")
def law(lm, a0, r):
    gN = G*10**lm*MSUN/(r*KPC)**2; g = gN/2+np.sqrt(gN**2/4+a0*gN); fr = np.sqrt(gN/(gN+4*a0)); x = g/a0
    rho = (2*(g-gN)-2*(g*(1+fr)/2-gN))/(r*KPC)/(4*np.pi*G); return gN, g, x, rho
def nu_shell(lm, a0, r):                                       # l = 2 shell response of the linearised law, by shooting-free matrix
    n = 1500; lr = np.linspace(np.log(1e-2), np.log(3e4), n); h = lr[1]-lr[0]; rr = np.exp(lr); i = np.argmin(abs(lr-np.log(r)))
    x = law(lm, a0, rr)[2]; from scipy.linalg import solve_banded
    def sol(Cp, Ct):
        f = .5*(Cp[1:]*rr[1:]+Cp[:-1]*rr[:-1])/h; d = np.zeros(n); d[:-1] -= f; d[1:] -= f; d -= L*(L+1)*Ct*rr*h
        d[0] -= Cp[0]*rr[0]*L; d[-1] -= Cp[-1]*rr[-1]*(L+1); ab = np.zeros((3, n)); ab[0, 1:] = f; ab[1] = d; ab[2, :-1] = f
        b = np.zeros(n); b[i] = 1; return solve_banded((1, 1), ab, b)[i]
    return sol((x*x+2*x)/(1+x)**2, x/(1+x))/sol(np.ones(n), np.ones(n))
umax = np.sqrt(4*np.pi*G*RHOBAR*4)/(10/(1e3*KPC))/1e3           # km/s at z = 3 for k_J(comoving) = 10 per Mpc
Oself = np.sqrt(4*np.pi*G*RHOBAR/3); say(f"  clustering line: stress speed at most {umax:.1f} km/s; rotation the mean density can hold {Oself:.2e} /s = {Oself/H0:.2f} H0")
tab = []
for foot, a0 in A0.items():
    for lm in LOGM:
        for r in RS:
            gN, g, x, rho = law(lm, a0, r); nu = nu_shell(lm, a0, r)
            for w in WS:
                W0 = L*w*1e3/(r*KPC); req = {e: (1-e)*(nu-1)*W0**2/(8*np.pi*G)*(2*L+1)/ (2*L+1)/RHOBAR for e in (.1, .5)}
                need = W0*L/(L+1)/L*1.0                          # kindest: rate counted (l+1) times, Omega >= l w/((l+1) r)
                vc = np.sqrt(g*r*KPC)
                d = {"D1 cosmic rotation, CMB limit": 7.6e-10*H0, "D1 loosest, omega = H0": H0, "D2 halo spin 0.1": .1*np.sqrt(2)*vc/(r*KPC),
                     "D3 large-scale shear": H0, "D4 gravitomagnetic": 4*g*w*1e3/C**2, "D6 held by own weight": Oself}
                need = L*w*1e3/((L+1)*r*KPC)
                fails = {k: bool(v < need) for k, v in d.items()}; fails["D5 own motion"] = bool(umax < w*L/(L+1))
                tab.append(dict(foot=foot, logM=lm, r=r, w=w, nu=nu, W0=W0, need_gain=req[.1], need_gain05=req[.5], need_rate=need,
                                rates=d, fails=fails, vc=vc/1e3, g=g, gN=gN, rho=rho, Mx=(g-gN)*(r*KPC)**2/G/MSUN))
out["cells"] = tab; prim = [t for t in tab if t["r"] == 30]
for t in prim:
    d = t["rates"]; say(f"  {t['foot'][:5]} logM {t['logM']:5.2f} w {t['w']:4.0f}: need gain {t['need_gain']:.2e} (eps .5: {t['need_gain05']:.2e}); W0 {t['W0']:.2e}/s = {t['W0']/H0:.0f} H0; rate/needed (kindest): "
        + ", ".join(f"{k[:2]} {v/t['need_rate']:.1e}" for k, v in d.items()) + f"; D5 speed {umax/(t['w']*L/(L+1)):.2f}")
ref = {(9.4, 'canonical'): 1.2e5, (10.45, 'canonical'): 3.3e4, (11.5, 'canonical'): 7.5e3, (9.4, 'alt'): 1.3e5, (10.45, 'alt'): 3.7e4, (11.5, 'alt'): 8.5e3}
if not MUT: check("C1: NWT1's shortfall at 30 kpc, 100 km/s", all(abs(t["need_gain"]/ref[t["logM"], t["foot"]]-1) < .06 for t in prim if t["w"] == 100))
xs = np.array(sorted(gain)); lg = [np.log([max(gain[x][j], 1e-3) for x in xs]) for j in (0, 1)]
for t in prim:
    if t["w"] == 100:
        q = [np.exp(np.log(t["need_gain"])*0+brentq(lambda y: np.interp(y, np.log(xs), lg[j])+max(0, y-np.log(xs[-1]))*(s3, s4)[j]-np.log(t["need_gain"]), 0, 30)) if t["need_gain"] > 1 else 1. for j in (0, 1)]
        t["hand_rate"] = q; say(f"  hand-made medium, {t['foot'][:5]} logM {t['logM']}: micro-gyroscope rate/W0 {q[0]:.0f} (3 coord.), {q[1]:.0f} (4 coord., extrapolated if above 1000); tuning 1/(2R) = {1/(2*t['need_gain']):.1e}; one turn {2*np.pi/(q[1]*t['W0'])/GYR*1e3:.2g} Myr")
u = 100e3; say(f"  energy: flow at 100 km/s holds {u*u/2:.1e} J/kg, weighs u^2/c^2 = {(u/C)**2:.1e} of the medium: gravitates negligibly")
say(f"  T4: rotation held by own weight needs rho >= 3 W0^2/(4 pi G) = {3*prim[0]['W0']**2/(4*np.pi*G)/RHO0:.2e} x the true mean at 30 kpc, 100 km/s")

say("== S4. Non-linear: collecting the mass ==")
kernT = lambda x, q: (1-x)-q[0]*(np.pi*(q[1]+x*q[2])**2*q[2]+4/3*np.pi*(q[1]+x*q[2])**3)
E = lambda a: np.sqrt(OM/a**3+1-OM); conf = quad(lambda a: 1/(a*a*E(a)*H0), 1e-4, 1)[0]
say(f"  comoving factor: conformal age {conf/GYR:.1f} Gyr")
def vmin(Mx, r, w, D):                                         # least v/w in T5; lengths in m; D = distance factor (s)
    rho = RHOBAR; f = lambda x: Mx*TAGE*w*(1-x)/(2*r)-rho*(np.pi*(r+x*w*D)**2*w*D+4/3*np.pi*(r+x*w*D)**3)
    return 0. if f(0) <= 0 else brentq(f, 0, 1)
for t in prim:
    a0 = A0[t["foot"]]; r = t["r"]*KPC; w = t["w"]*1e3; Mx = t["Mx"]*MSUN
    psi = quad(lambda y: law(t["logM"], a0, np.exp(y))[1]*np.exp(y)*KPC, np.log(t["r"]), np.log(3000.))[0]
    b2 = r*r*(1+2*psi/w**2); thr = RHOBAR*w*np.pi*b2*2*np.pi*r/w
    h = 1e-4; sl = -(np.log(law(t["logM"], a0, t["r"]*(1+h))[3])-np.log(law(t["logM"], a0, t["r"])[3]))/np.log(1+h)
    c = np.sqrt(t["g"]*r/sl); Re = c/np.sqrt(2*np.pi*G*RHOBAR); Me = 2*c*c*Re/G/(10**t["logM"]*MSUN)
    t["N1_short"] = Mx/thr; t["N2"] = dict(c=c/1e3, faster=bool(c > w), cluster=bool(c/1e3 <= umax and w/1e3 <= umax), mass=Me, ok=bool(c > w and c/1e3 <= umax and Me <= SUPPLY))
    t["tube_Mpc"] = np.sqrt(Mx/(2*np.pi*RHOBAR*r))/KPC/1e3
    t["N3"] = (vmin(Mx, r, w, TAGE)*t["w"], vmin(Mx, r, w, conf)*t["w"]); t["slow"] = t["g"]/t["gN"]
    t["B_halo_local"] = .9*(t["nu"]-1)*t["W0"]**2/(8*np.pi*G)/t["rho"]
    say(f"  {t['foot'][:5]} logM {t['logM']:5.2f} w {t['w']:4.0f}: M_x/M_b {Mx/MSUN/10**t['logM']:.2f}; N1 short by {t['N1_short']:.1e}; N2 c {c/1e3:.0f} km/s, mass {Me:.0f} M_b, ok {t['N2']['ok']}; "
        f"tube {t['tube_Mpc']:.1f} Mpc; N3 least element speed {t['N3'][0]:.0f} (static), {t['N3'][1]:.0f} (comoving) km/s; N4 slows by {t['slow']:.2f}")
# C4: T5 against a particle sum: elements converge on the track with speed v, chosen to fill the ball as much as they can
r, w, v, T = 1., 1., .5, 12.; n = 400000; rg = np.random.default_rng(4)
a = r+v*T; z = rg.uniform(-a, w*T+a, n); s = a*np.sqrt(rg.random(n)); vol = np.pi*a*a*(w*T+2*a)/n
tm = np.linspace(0, T, 241); tot = 0.
hit = np.clip(z/w, 0, T); need = np.maximum(s-0., 0)/v; start = hit-need             # walk radially to the axis, arrive as the ball passes
for tt in tm:
    rad = np.where(tt < hit, np.minimum(s, np.maximum(0, v*(hit-tt))), 0.)           # s if not yet started
    tot += vol*np.sum(rad**2+(z-w*tt)**2 < r*r)*(T/240)
lim = 2*r/(w-v)*(np.pi*a*a*w*T+4/3*np.pi*a**3); plain = 4/3*np.pi*r**3*T
check("C4: T5 holds for a converging toy flow and the flow does gather", tot < lim and tot > 3*plain, f"sum {tot:.0f}, limit {lim:.0f}, no gathering {plain:.0f}")
# C5: Newtonian focusing by integrating one orbit
def peri(b, w=1., M=1.):
    p = np.array([-2000., b]); q = np.array([w, 0.]); m = 1e9
    for _ in range(400000):
        d = np.hypot(*p); dt = .002*d**1.5/(1+d*w*w)**.5; q = q-p/d**3*dt/2; p = p+q*dt; q = q-p/np.hypot(*p)**3*dt/2
        dn = np.hypot(*p)
        if dn > d and d < 50: return d
    return m
b = 5.; rp = peri(b); check("C5: focusing b^2 = r^2(1+v_esc^2/w^2)", abs(b*b/(rp*rp*(1+2/rp))-1) < .01, f"{b*b/(rp*rp*(1+2/rp)):.4f}")

say("== S5. Word ==")
words = {}
for foot in A0:
    c = [t for t in prim if t["foot"] == foot]
    drv = all(all(t["fails"].values()) for t in c); n1 = all(t["N1_short"] > 1 for t in c); n2 = all(not t["N2"]["ok"] for t in c)
    for t in c:
        for k, f in t["fails"].items():
            if not f: say(f"  {foot} logM {t['logM']} w {t['w']:.0f}: driver '{k}' reaches the rate")
    words[foot] = "NOT EVALUABLE" if not all(o for _, o in chk) else ("ESCAPE CLOSED" if drv and n1 and n2 else "ESCAPE OPEN")
    say(f"  {foot}: drivers all fail {drv}, N1 fails {n1}, N2 fails {n2} -> {words[foot]}")
out["words"] = words; out["checks"] = chk; out["umax"] = umax
suf = "_MUTATE" if MUT else ""
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"nwt10{suf}.json"), "w"), indent=1, default=float)
say(f"checks {sum(o for _, o in chk)}/{len(chk)}")
sys.exit(0 if all(o for _, o in chk) and set(words.values()) == {"ESCAPE CLOSED"} else 1)

#!/usr/bin/env python3
"""Reviewer B, route OBS. (1) own weighting, written without the route's program; (2) late gas infall under the law;
(3) joint selection on a0 and the vacuum energy. x = vacuum density / measured. MUTATE=1 switches the law's extra pull off
in part 2: then no shell can be captured and the check must fail (exit 1)."""
import os, sys
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import erfc
if not hasattr(np, "trapezoid"): np.trapezoid = np.trapz
MUT = os.environ.get("MUTATE") == "1"
bad = []
def chk(n, ok, v=""):
    print(("PASS " if ok else "FAIL ")+n, v)
    if not ok: bad.append(n)
Om, OL, h, ns, s8 = .315, .685, .674, .965, .811; fb = 1/6.41
G, c, Ms, Mpc = 6.674e-11, 2.998e8, 1.989e30, 3.0857e22
H0 = h*1e5/Mpc; rc = 3*H0**2/(8*np.pi*G); A0 = .456*c*np.sqrt(G*OL*rc)
# --- ripples: BBKS shape with Sugiyama's baryon factor (the route used Eisenstein-Hu)
Ob = Om*fb; Gam = Om*h*np.exp(-Ob*(1+np.sqrt(2*h)/Om))
k = np.geomspace(1e-5, 1e3, 6000)                      # h/Mpc
q = k/Gam; T = np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
def sig(R):
    y = k*R; W = 3*(np.sin(y)-y*np.cos(y))/y**3
    return np.sqrt(np.trapezoid(k**(3+ns)*T*T*W*W, np.log(k)))
sigM = lambda M: s8*sig((3*M*h/(4*np.pi*Om*2.775e11))**(1/3))/sig(8.)
# --- growth by integration; D normalised to a at early times
def D(a, x):
    E = lambda u: np.sqrt(Om*u**-3+OL*x)
    return 2.5*Om*E(a)*quad(lambda u: (u*E(u))**-3, 0, a, limit=300)[0]
D1 = D(1., 1.); Dinf = np.array([D(60., 1.)])[0]        # frozen by a = 60; scales as x^(-1/3)
chk("frozen growth scales as x^(-1/3)", abs(D(60., 30.)/(Dinf*30**(-1/3))-1) < 2e-3)
X = np.geomspace(1e-6, 1e6, 1201)
def F(M, st):
    nu = 1.6293*D1/(sigM(M)*Dinf*X**(-1/3))
    if not st: return erfc(nu/np.sqrt(2))
    v = np.linspace(0, 12, 6001)[1:]; f = lambda n: .3222*np.sqrt(2*.707/np.pi)*(1+(.707*n*n)**-.3)*np.exp(-.707*n*n/2)
    return np.array([np.trapezoid(f(n+v), v) for n in nu])
def stat(W, prior=0.):
    w = W*X**(1+prior); C = np.concatenate([[0], np.cumsum((w[1:]+w[:-1])/2*np.diff(np.log(X)))]); C /= C[-1]
    return .456/np.sqrt(np.exp(np.interp(.5, C, np.log(X)))), 100*np.interp(0, np.log(X), C)
print("1. OWN WEIGHTING: median kappa canonical, chance (per cent) of ours or higher; route in brackets")
FF = {}
for M, r in ((1e10, "0.039 1.1"), (1e11, "0.058 2.2"), (1e12, "0.090 4.8")):
    FF[M] = F(M, True); print(f"  above {M:.0e}: Sheth-Tormen {stat(FF[M])[0]:.3f} {stat(FF[M])[1]:.1f} [{r}]; Press-Schechter {stat(F(M,False))[0]:.3f} {stat(F(M,False))[1]:.1f}")
chk("main case agrees with the route", abs(stat(FF[1e12])[1]/4.82-1) < .15)

print("2. LATE INFALL. A shell in plain Hubble flow; the law's extra pull of one galaxy switches on; largest mass that turns back")
def captured(x, Mb, zon):
    """largest total mass (Msun) of smooth surroundings that ever turns round; matter inside a shell pulls as usual"""
    HL = H0*np.sqrt(OL*x)
    aon = min(1/(1+zon), (.1*Om/(OL*x))**(1/3))           # not later than when vacuum is a tenth of matter
    ton = 2/(3*HL)*np.arcsinh(np.sqrt(OL*x/Om*aon**3))
    def back(lM):
        M = 10**lM*Ms; r0 = (3*M/(4*np.pi*Om*rc))**(1/3)*aon
        v0 = r0*H0*np.sqrt(Om*aon**-3+OL*x)
        def f(t, y):
            b = G*Mb*Ms/y[0]**2; e = 0. if MUT else (-b+np.sqrt(b*b+4*b*A0))/2
            return [y[1], -G*M/y[0]**2+HL**2*y[0]-e]
        ev = lambda t, y: y[1]; ev.terminal = True
        s = solve_ivp(f, (ton, ton+12/HL), [r0, v0], events=ev, rtol=1e-8, max_step=.1/HL)
        return len(s.t_events[0]) > 0
    lo, hi = 9., 17.
    if not back(lo): return 0.
    for _ in range(22):
        m = (lo+hi)/2; lo, hi = (m, hi) if back(m) else (lo, m)
    return 10**lo
xs = np.geomspace(1e-2, 1e4, 13); res = {}
for Mb in (6e10, 1.56e11):
    for zon in (2., 0.):
        res[Mb, zon] = np.array([captured(x, Mb, zon) for x in xs])
        print(f"  ordinary mass {Mb:.2e}, on from z = {zon:.0f} at the latest: mass captured / 1e12 at x = .01 .. 1e4:", np.array2string(res[Mb, zon]/1e12, precision=2, suppress_small=True))
chk("the law captures surroundings that Newton lets go", res[6e10, 2.][4] > 1e11, f"{res[6e10,2.][4]:.2e} Msun at x = 1")
if not MUT:
    print("  weight = share of matter in halos > 1e12, times (1 + captured/1e12), never above 1. Upper estimate: isolated galaxies, no outside field")
    for M in (1e12, 1e11):
        for key, v in res.items():
            sc = v/1e12*(M/1e12)**-.25                     # captured per own mass goes as M^(-1/4) in the weak limit
            R = np.exp(np.interp(np.log(X), np.log(xs), np.log(sc+1e-12)))
            for part in (1., .3):
                a = stat(np.minimum(1, FF[M]*(1+part*R)))
                print(f"    halos > {M:.0e}, {key}, part of the captured gas that counts {part}: median {a[0]:.3f}, chance {a[1]:.2f} per cent (without: {stat(FF[M])[0]:.3f}, {stat(FF[M])[1]:.2f})")
print("3. JOINT SELECTION. prior flat in x, any prior in a0, weight W(x, a0)")
# seen from our a0 the rest is a slice at fixed a0: compare slice with the marginal for a weight that does not split
la = np.linspace(-2, 2, 81)                                # log10 a0/ours
Wj = lambda t: np.interp(np.log(X)+t*2.3026*.5, np.log(X), FF[1e12])*1/(1+10**(-t)*.1)   # example: extra pull shifts x by a0^(1/2)
sl = stat(Wj(0.))
print(f"  slice at our a0: median {sl[0]:.3f}, chance {sl[1]:.1f} per cent, whatever the prior in a0")
for p, n in ((0, "ln a0"), (1, "a0")):
    H = np.zeros(400); ed = np.linspace(-6, 6, 401)
    for t in la:
        w = Wj(t)*X*10**(p*t); H += np.histogram(np.log10(.456)+t-.5*np.log10(X), ed, weights=w)[0]
    C = np.cumsum(H)/H.sum(); mid = ed[1:]
    print(f"  all a0 within 100 times ours, flat in {n}: median kappa {10**np.interp(.5, C, mid):.3f}; the edges of the a0 range set it")
print("RESULT", bad or "all checks pass"); sys.exit(bool(bad))

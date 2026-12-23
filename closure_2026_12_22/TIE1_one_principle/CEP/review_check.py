"""Own check of the review's points with cep.py's functions (information only)."""
import io, contextlib, numpy as np
src = open('cep.py').read().split("res = {}; TP = {}")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
MD = hist_[MAIN]; W, S, ts, tp, D = weight(MD, tL0)
def summ(n, K, w):
    K = np.ravel(K); w = np.ravel(w); i = np.argsort(K); C = np.cumsum(w[i]); C /= C[-1]; return K[i], C
def line(n, K, w, k0):
    K, C = summ(n, K, w); print(f"{n:42s} median {np.interp(.5,C,K):.3f}, ours or more {100*(1-np.interp(k0,K,C)):.1f}%")
own = T*Vc(T, tL0)*S; C = np.cumsum(own); C /= C[-1]; tm = np.interp(.5, C, T)
print("our region: median time %.2f Gyr, alt kappa then %.3f; made after 13.8 / 8.8 Gyr: %.3f / %.3f" % (tm, .377/np.sqrt(crit(tm, 1.)), 1-np.interp(13.8, T, C), 1-np.interp(8.8, T, C)))
for d in (0, 3, 5, 8): line(f"alt, looked at {d} Gyr after", .377/np.sqrt(crit(T[None, :]+d, XX[:, None])), D*XX[:, None], .377)
W0 = weight(MD, tL0, False)[4]
for d in (0, 3, 5, 8): line(f"  the same without halo factor", .377/np.sqrt(crit(T[None, :]+d, XX[:, None])), W0*XX[:, None], .377)
u = np.geomspace(.02, 2, 4000); f = u**2*Vc(u, 1.)/1; f = u**2*radius(1.5*u)**3*u**-1*1.
# one star time t: rho V_c(t, tL) with tL = t/u, so rho ~ u^2 and V_c ~ (1/u)^1 radius^3
f = u**2*(1/u)*radius(1.5*u)**3; j = np.argmax(f); g = u[f > .9*f.max()]; print("sharp star time: best t/t_L %.4f, factor %.2f, 90 per cent from %.2f to %.2f" % (u[j], np.sqrt(8*np.pi/3)/u[j], g[0], g[-1]))
print("c/a0 over t_peak:", round(c/o.A0/GY/tp, 1), " density range of the 68 per cent:", round((1.113/.137)**2))
w = W*XX/np.sqrt(XX)**-1; k = .456/np.sqrt(XX); print("most likely per ln kappa %.3f, per unit kappa %.3f" % (k[np.argmax(W*XX)], k[np.argmax(W*XX/k)]))
V = (G*1e11*o.Msun*o.A0)**.25; unit = V/o.A0/GY; Tc = np.r_[1e-4, np.geomspace(.05, .4, 140)]*tL0; Tg = np.geomspace(1e-4, 3e3, 700)
from numpy import exp
for n, sf in (("one burst", None), ("exponential", lambda t, q: exp(-t/q)/q), ("t exp", lambda t, q: t*exp(-t/q)/q**2)):
    e = []
    for q in Tc:
        if sf is None: a = np.geomspace(1e-5, 3e4, 500); e.append(np.trapezoid(a*Ker(a)*Vc(q+a, tL0), np.log(a)))
        else: e.append(np.trapezoid(Tg*Vc(Tg, tL0)*entropy_rate(lambda t: np.where(t > 0, sf(t, q), 0), Tg), np.log(Tg)))
    e = np.array(e); j = np.argmax(e); N = Tc[j]/unit; r = (59/N)**(4/3)
    print(f"disc clock, {n:12s} best {Tc[j]/tL0:.3f} t_L, N for our a0 {N:.0f}, left at the start {e[0]/e[j]:.2f}; N = 59: kappa {.456*r:.2f} canonical, {.377*r:.2f} alt; N = 2 pi: {.456*(2*np.pi/N)**(4/3):.3f}")

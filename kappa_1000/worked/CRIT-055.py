"""CRIT-055: the law's energy laid on the unitary matrix model of Gross, Witten and Wadia. python3 -B CRIT-055.py
Units: energy a0^2/(4 pi G), flux D = 4 pi G P/a0, pull E = g/a0. t = 2/lambda is the model's coupling, F = ln Z / N^2."""
import numpy as np, mpmath as mp
from scipy.optimize import minimize
Fg = lambda t: t - .5*np.log(t) - .75      # gapped (weak) side, t > 1
F0 = lambda t: t*t/4                       # gapless (strong) side, t < 1
F = lambda t: np.where(t > 1, Fg(np.maximum(t, 1e-300)), F0(t))
print("A. The model's free energy, two ways: exact determinant at finite N (carried to large N), and 200 eigenvalues put at rest")
def exact(N, t):
    mp.mp.dps = 60; b = [mp.besseli(k, N*mp.mpf(t)) for k in range(N)]
    return float(mp.log(mp.det(mp.matrix([[b[abs(i-j)] for j in range(N)] for i in range(N)])))/N**2)
def saddle(t, N=200):
    def neg(th):
        d = (th[:, None]-th[None, :])/2; np.fill_diagonal(d, np.pi/6); L = np.log(4*np.sin(d)**2); c = 1/np.tan(d); np.fill_diagonal(c, 0.)
        return -(t*np.cos(th).mean()+L.sum()/(2*N*N))*N, -(-t*np.sin(th)+c.sum(1)/N)
    x0 = ((np.arange(N)+.5)/N*2*np.pi-np.pi)*(1. if t < 1 else .8/np.sqrt(t))
    r = minimize(neg, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=5000, maxfun=9000, ftol=1e-14, gtol=1e-8)); return -r.fun/N-np.log(N)/N
for t in (.4, .8, 1.25, 2., 4.):
    a, b = exact(12, t), exact(24, t); print(f"   t = {t:4.2f}: determinant {(4*b-a)/3:9.5f}   eigenvalues at rest {saddle(t):8.4f} (good to about 0.005)   formula {float(F(t)):9.5f}")
print("   Jumps at t = 1 of F and its first three derivatives:", Fg(1.)-F0(1.), (1-.5)-.5, .5-.5, -1.-0., "(third order)")
print("\nB. The law on the model. w(D) = -ln(1-D) - D = u - ln u - 1, u = 1-D;  partner w*(E) = E - ln(1+E) = v - ln v - 1, v = 1+E.")
print("   2F = 2t - ln t - 3/2 = s - ln s - 1 + (ln 2 - 1/2) with s = 2t. The scale is forced. Transition: s = 2.")
print("   Partner, s = 1+E: transition at E = 1, g = a0; the law holds only ABOVE it.  Energy itself, s = 1-D <= 1: always on the gapless side.")
print("   Below g = a0 the model says D = (1+E)/4 instead of E/(1+E):")
for E in (2., 1., .5, .3, .1, .03):
    D = E/(1+E) if E > 1 else (1+E)/4; print(f"     g/a0 = {E:5.2f}: Newtonian pull g_N/a0, law {E*E/(1+E):7.4f}, model {E-D:8.4f}")
print("   For g < a0/3 the model asks for negative ordinary mass.")
print("\nC. Energy at zero push. Gapless side: W = E D - 2F = 2D^2 - D, so W(0) = 0 exactly: an empty strong side carries no energy.")
print("   If the law's own zero is kept instead, the strong side stands at ln 2 - 1/2 =", round(np.log(2)-.5, 4), " kappa", round(np.sqrt(4*np.pi/(np.log(2)-.5)), 2))
print("\nD. Free offset: potential 2cos(th) -> 2cos(th) + 2b adds 2b t to 2F. Then s = 2(1+b)t and the transition moves to E = 1 + 2b.")
def W0(b):                                 # numeric Legendre transform at D = 0: W(0) = - min over s of 2F
    t = np.concatenate([np.linspace(1e-6, 20, 2000001), np.linspace(20, 2000, 200001)]); return -np.min(2*F(t)+2*b*t)
for b in (0., -.2, -.4, -.46, -.5, -.6, -.9, -.999):
    an = 2*b*b if b >= -.5 else .5-np.log(2*(1+b)); wn = W0(b)
    print(f"   b = {b:6.3f}: transition at g/a0 = {1+2*b:6.3f};  W(0) = {wn:8.4f} (formula {an:8.4f});  kappa = " + (f"{np.sqrt(4*np.pi/an):6.3f}" if an > 1e-9 else "none (no vacuum energy)"))
print("   The law down to 0.08 a0 needs b <= -0.46; every b from there to -1 is allowed and kappa runs from 5.45 to 0.")
print(f"   The fitted 1/2 would need ln(2+2b) = {.5-16*np.pi:.2f}: b tuned to within e^-50 of -1.")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

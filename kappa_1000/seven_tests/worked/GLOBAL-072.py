# GLOBAL-072: full absorption along the future light cone and Bode's integral, for a one-pole response X Gam/(s + Gam), Gam = a0/c, X = strength (goes with calm density). Units H_L = 1.
import numpy as np
from scipy.integrate import quad
F = np.sqrt(8 * np.pi / 3); ALT = np.sqrt(.685); pi = np.pi
def bode(num, den, how):                                                    # Int_0^inf ln|S| dw, S = num/den, polynomials in s
    f = lambda w: np.log(abs(np.polyval(num, 1j * w) / np.polyval(den, 1j * w)))
    if how == "quad": return quad(f, 0, 1, limit=400)[0] + quad(lambda u: f(1 / u) / u**2, 0, 1, limit=400)[0]
    t, k = np.linspace(-18, 18, 400001, retstep=True); w = np.exp(t); return float(np.sum(f(w) * w) * k)
print("1. Bode's integral over pi. a) response times an unstable mode of rate n (n = 1 or 3): S = (s+Gam)(s-n)/((s+Gam)(s-n)+k)")
for n, G, k in ((3, 4, 20), (3, 10, 40), (3, 10, 400), (3, 50, 200), (1, 2, 5), (1, 30, 90)):
    num = np.polymul([1, G], [1, -n]); den = np.polyadd(num, [k]); print(f"   n={n} Gam={G:3} k={k:3}: {bode(num,den,'quad')/pi:.4f}, second way {bode(num,den,'sum')/pi:.4f}   settles: {max(np.roots(den).real) < 0}")
print("   always n, whatever Gam and k: an identity. The loop settles only if Gam > n and k > n Gam:")
for n in (3, 1): print(f"     Gam > {n} H_L means kappa > {n*F:.2f} canonical, {n*F*ALT:.2f} alt")
for G in (.173, 2.9, 3.1):
    ks = np.geomspace(1e-3, 1e6, 4000); print(f"     n=3, Gam={G}: some strength settles it: {any(max(np.roots([1, G-3, k-3*G]).real) < 0 for k in ks)}")
print("   b) the response alone, S = (s+Gam)/(s+Gam+X Gam): the integral is -(pi/2) X Gam")
for G, X in ((.2, 30), (2, 3), (6, 1)): print(f"   Gam={G} X={X}: {bode([1,G],[1,G+X*G],'quad')/pi:.4f}, second way {bode([1,G],[1,G+X*G],'sum')/pi:.4f}, -X Gam/2 = {-X*G/2}")
print("   negative, so it is never +3 pi H; its size is 3 pi H when X Gam = 6 H")
print("2. Loss of a wave's height along the light cone; density falls as e^(-3Ht), frequency as e^(-Ht); index^2 = 1 + X/(1 - i w/Gam)")
def depth(X, G, w0, how):
    g = lambda t: (lambda w, x: w * np.sqrt(1 + x / (1 - 1j * w / G)).imag)(w0 * np.exp(-t), X * np.exp(-3 * t))
    if how == "quad": return quad(g, 0, 30, limit=400)[0]
    t, k = np.linspace(0, 30, 300001, retstep=True); y = g(t); return float(k * (y.sum() - (y[0] + y[-1]) / 2))
for G, X in ((.2, 30), (2, 3), (6, 1)): print(f"   Gam={G} X={X} (X Gam = 6): " + ", ".join(f"start w={w0:g}: {depth(X,G,w0,'quad'):.4f} ({depth(X,G,w0,'sum'):.4f})" for w0 in (.1, 1, 10, 1e4)))
print("   never more than X Gam/(6 H): finite, so absorption is never complete; and at its best it depends on the same product X Gam as 1b.")
print("3. If one sets both sizes anyway (X Gam = 6 H) and takes X = 4 pi G rho_calm/Gam^2: Gam/H_L = (rho_calm/rho_DE)/4, one line of answers")
for r, name in ((.265 / .685, "today's mean, 0.387"), (1, "equal"), (.265 / .685 / 8, "when space has doubled"), (.265 / .685 * 8, "at redshift 1")):
    print(f"   rho_calm/rho_DE {name}: kappa = {r/4*F:.3f} canonical, {r/4*F*ALT:.3f} alt")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

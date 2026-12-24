"""ELAST-073: trace response and loss of the push in the action on record. python3 -B ELAST-073.py
Unit: a0^2/(4 pi G). Rates in units of a0/c."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
D0, eps = .0741, .003
W = lambda E: np.log1p(E) - E / (1 + E)
tr = lambda E: 2 * E * E / (1 + E) - 4 * W(E)          # -energy + 3 pressure for a frozen-in flux
Eof = lambda D: D / (1 - D)
print("A. Trace of the push's stress, flux carried along as space grows (|P| ~ volume^(-2/3)); pressure = -W + (2/3)|P| dW/d|P|")
for E in (.01, .1, 1., 10., 100.):
    D = E / (1 + E); f = lambda V: V * W(Eof(D * V ** (-2 / 3))); h = 1e-4
    p = -(f(1 + h) - f(1 - h)) / (2 * h); print(f"   E = {E:6.2f}: trace {tr(E):10.6f}  by moving the volume {3*p - W(E):10.6f}")
print("   It goes to zero for a weak push (E small), not for a fast one. With no flux (even space) it is exactly 0.\n")
print("B. Shake the volume by 1 per cent at rate w and read the trace through one full turn (no time derivative of y or P in the action)")
def E_full(D):                                          # with threshold and eps
    if D <= D0: return 0.
    return brentq(lambda E: max(D0, E / (1 + E)) + eps * E - D, 0, 1e5, xtol=1e-14)
def W_full(D): return quad(E_full, 0, D, points=[D0] if D > D0 else None, limit=200)[0]
for Dm in (.0745, .3, .9):
    for w in (.01, 1., 100.):
        t = np.linspace(0, 2 * np.pi / w, 401)[:-1]; x = .01 * np.cos(w * t); D = Dm * np.exp(-2 * x / 3)
        y = np.array([2 * d * E_full(d) - 4 * W_full(d) for d in D])
        a, b = 2 * np.mean(y * np.cos(w * t)) / .01, 2 * np.mean(y * np.sin(w * t)) / .01
        print(f"   D = {Dm:5.4f}, w = {w:6.2f}: in step {a:10.5f}   out of step (loss) {b:9.1e}")
print("   The answer in step does not depend on w; the loss is zero. Fast = slow, area = 0, also across the threshold.\n")
print("C. Loss put in by hand (one relaxation, gap 1): (2/pi) x area of the loss curve over ln(w)")
for rate in (.01, 1., 100.):
    print(f"   rate {rate:6.2f}: {2/np.pi*quad(lambda u: (np.exp(u)/rate)/(1+(np.exp(u)/rate)**2), -40, 40, points=[np.log(rate)], limit=400)[0]:.6f}")
print("   The area gives back the gap that was put in and does not see the rate, so a rate a0/c would fix nothing.\n")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

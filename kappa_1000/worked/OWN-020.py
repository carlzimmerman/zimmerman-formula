"""OWN-020 (and every route with a hidden scalar that sets the push's strength): is the law's energy convex or concave in the flux squared? python3 -B OWN-020.py"""
import numpy as np
x = np.linspace(.001, .999, 2000); z = x * x; w = -np.log1p(-x) - x; s = .5 / (1 - x)
print("law: d w/d(x^2) = 1/(2(1-x)) rises with the flux:", bool((np.diff(s) > 0).all()), "-> convex in x^2; check by differences, largest error", f"{np.abs(np.gradient(w, z)[5:-5] / s[5:-5] - 1).max():.1e}")
print("a healthy scalar f that sets the strength: energy = least value over f of exp(2 f) x^2/2 + U(f), the least of many straight lines in x^2 -> concave in x^2, for every U")
f = np.linspace(-6, 6, 4001)
for name, U in (("U = f^2/2", f * f / 2), ("U = cosh f - 1", np.cosh(f) - 1), ("U = |f|", abs(f)), ("U = f^4", f ** 4)):
    W = np.array([(np.exp(2 * f) * q / 2 + U).min() for q in z]); d = np.gradient(W, z); print(f"   {name:15s}: slope in x^2 at small, middle, large flux {d[20]:.3f} {d[1000]:.3f} {d[-20]:.3f}   law {s[20]:.3f} {s[1000]:.3f} {s[-20]:.3f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

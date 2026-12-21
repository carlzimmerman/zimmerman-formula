"""Is 'conformally coupled' load-bearing? Same reading (resting worldline, less the flat function), other couplings xi. H = 1, massless.
De Sitter function: G = Gamma(3/2+nu) Gamma(3/2-nu)/(16 pi^2) 2F1(3/2+nu, 3/2-nu; 2; (1+Z)/2), nu^2 = 9/4 - 12 xi, Z = cosh tau (timelike; real part)."""
import mpmath as mp
mp.mp.dps = 30
def G(tau, xi):
    nu = mp.sqrt(mp.mpf(9)/4 - 12*xi); a, b = mp.mpf(3)/2+nu, mp.mpf(3)/2-nu
    return mp.re(mp.gamma(a)*mp.gamma(b)/(16*mp.pi**2)*mp.hyp2f1(a, b, 2, (1+mp.cosh(tau))/2 + mp.mpc(0, mp.mpf(10)**-28)))
flat = lambda t: -1/(4*mp.pi**2*t**2)
unit = 1/(48*mp.pi**2)
print("variance read at rest less the flat vacuum, in units of H^2/(48 pi^2), at shrinking time separation tau (in 1/H)")
print("      xi      tau=1e-1     1e-2      1e-3      1e-4   -> limit")
for xi, nm in ((mp.mpf(1)/6, "1/6 conformal"), (mp.mpf('0.15'), "0.15"), (mp.mpf('0.18'), "0.18"), (mp.mpf('0.1'), "0.10"), (mp.mpf('0.01'), "0.01 (near minimal)")):
    v = [mp.re((G(t, xi)-flat(t))/unit) for t in (mp.mpf('1e-1'), mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4'))]
    print(f"  {nm:20s}" + "  ".join(f"{float(x):9.3f}" for x in v) + ("   finite" if abs(v[3]-v[2]) < 1e-3 else "   grows without end (logarithm)"))
xi = mp.mpf('0.15'); t = mp.mpf('1e-3'); print("log slope per factor 10 in tau at xi = 0.15:", mp.nstr((G(t/10, xi)-G(t, xi)-flat(t/10)+flat(t))/unit, 6), " expected -(xi-1/6) 12/(8 pi^2) ln(0.1)... =", mp.nstr((xi-mp.mpf(1)/6)*12/(8*mp.pi**2)*mp.log(mp.mpf('0.1'))/unit, 6))

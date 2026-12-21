"""Does a body in a galaxy ever sample the average in P1? Own code.
Excess noise correlation: C(tau)/C(0) = 3[1/x^2 - 1/sinh^2 x], x = H tau/2 (thermal field at T = H/2pi).
A time average over a span t_obs of a frozen-ish Gaussian vector: simulate A(t) on that span with this correlation,
average |g + A(t)| - |A(t)| in time, and compare its scatter between bodies with the ensemble mean the law uses."""
import numpy as np, math
A0S = 3*math.sqrt(math.pi/2); R2 = math.sqrt(2/math.pi)
law = lambda x: (R2*math.exp(-(x*A0S)**2/2)+(x*A0S+1/(x*A0S))*math.erf(x*A0S/math.sqrt(2))-2*R2)/A0S
H = 67.4*math.sqrt(0.6847)/3.0856775814913673e19*3.15576e16     # per Gyr, dark energy alone
def C(t):
    x = np.minimum(np.abs(H*t/2), 300.0); out = np.ones_like(x); m = x > 1e-3
    out[m] = 3*(1/x[m]**2-1/np.sinh(x[m])**2); out[~m] = 1-x[~m]**2/5
    return out
rng = np.random.default_rng(7)
print("span of the average (Gyr), g/a0, law's pull/a0, scatter between bodies/a0, scatter/mean, share of bodies with a NEGATIVE pull")
for span in (0.23, 13.8, 1000.0, 1e5):
    n = 1500 if span <= 13.8 else 2000
    # sample points; for long spans use blocks of one correlation time (about 8/H apart is nearly independent)
    ts = np.linspace(0, span, 60 if span <= 1000 else 600)
    K = C(ts[:, None]-ts[None, :]); w, v = np.linalg.eigh(K); L = v*np.sqrt(np.clip(w, 0, None))
    A = np.einsum('ij,bjk->bik', L, rng.standard_normal((n, len(ts), 3)))
    r = np.linalg.norm(A, axis=2)
    for x in (0.05, 0.3, 1.0):
        g = x*A0S; p = (np.sqrt((A[:, :, 0]+g)**2+A[:, :, 1]**2+A[:, :, 2]**2)-r).mean(axis=1)/A0S
        print(f"  {span:9.2f}  {x:5.2f}  {law(x):.5f}  {p.std():.5f}  {p.std()/law(x):7.2f}  {np.mean(p<0):6.1%}   (sample mean {p.mean():.5f})")
# span needed for a 10 per cent scatter at g = 0.05 a0, from independent draws: N = (sd1/(0.1 mean))^2, about one draw per integral time
tt = np.linspace(-3000, 3000, 600001); Tint = float(np.sum((C(tt)[1:]+C(tt)[:-1])/2*np.diff(tt)))
print(f"integral time {Tint:.0f} Gyr;  N for 10% at 0.05 a0 = {(0.0287/(0.1*law(0.05)))**2:.0f} draws -> about {(0.0287/(0.1*law(0.05)))**2*Tint:.1e} Gyr")

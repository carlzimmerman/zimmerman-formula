"""balls: extra density at five radii with 24 and 48 quadrature nodes per panel, and with the clustering scale changed; and the law's own approach to first order in size/distance"""
from w_tab import *
r0, r2, m = light('n4'); B = Body(L.x, [0, 2], [r0, r2], rmax=2000., rmin=1e-4); X = np.array([.5, 3., 10., 40., 400.]); e = np.array([1., 9.])
a = Ball(B, X, eps=.05).linear(Hball(), e); b = Ball(B, X, eps=.02).linear(Hball(), e); c = Ball(B, X, eps=.05, fine=2).linear(Hball(), e)
for j in (0, 1): print('l =', 2*j, 'eta 1 and 9: clustering changed', np.round(b[j]/a[j]-1, 6).tolist(), 'steps halved', np.round(c[j]/a[j]-1, 6).tolist(), flush=True)
print('rho2/rho0 per unit ellipticity times x', np.round(a[1]/a[0]*X, 3).tolist())

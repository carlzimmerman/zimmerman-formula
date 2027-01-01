"""Q7: is the lapse harmed where the density blows up like 1/sqrt(distance) on a sheet?
Lapse equation on a K=0 slice:  N'' + (2R_s/R) N' = N [K_ij K^ij + 4 pi (rho_n + S)],  source ~ rho.
rho ~ |x|^(-a) with a<1 is integrable, so N' (the integral of the source) is continuous, N'' is not bounded.
The slope jump over a sheet = (finite mass per area ON the sheet) x N; a 1/sqrt caustic carries none, so the slope has no jump.
Check: model sheet in a ball, rho = rho0 + A/sqrt(R0-R) inside R0, zero outside; exact (smooth variable) against a plain grid that
knows nothing of the sheet."""
import numpy as np
from scipy.integrate import solve_ivp
R0, rho0, A = 1.0, 0.02, 0.03
# exact: R<R0 use y=sqrt(R0-R); N'' ... write u=R^2 N_R : u_R = 4 pi rho R^2 N, N_R = u/R^2
def inner():
    f = lambda y, z: [-2*y*z[1]/max((R0-y*y)**2, 1e-300), -2*y*4*np.pi*(rho0+A/y if y > 0 else 0)*(R0-y*y)**2*z[0]] if y > 0 else [0.0, -2*4*np.pi*A*R0**2*z[0]]
    y0 = np.sqrt(R0-1e-4); r = 1e-4
    c = 4*np.pi*(rho0+A/np.sqrt(R0-r))/3
    return solve_ivp(f, (y0, 0.0), [1+0.5*c*r*r, c*r**3], rtol=1e-12, atol=1e-15, method='DOP853', max_step=0.02)
s = inner(); N_R0, u_R0 = s.y[0, -1], s.y[1, -1]
# outside: N = a - u/R -> N(inf)=1 normalisation
Ninf = N_R0+u_R0/R0; Nex = N_R0/Ninf; Sex = u_R0/R0**2/Ninf
print('exact: N at the sheet %.10f, slope just inside = just outside = %.10f'%(Nex, Sex))
print(' plain grid, cells of size h, sheet somewhere inside a cell:')
last = None
for n in (200, 800, 3200, 12800, 51200):
    L = 4.0; R = (np.arange(n)+0.5)*L/n*1.0; h = L/n; e = np.arange(n+1)*h
    # cell averages of rho (exact integral over each cell)
    I = lambda x: rho0*np.minimum(x, R0)-2*A*np.sqrt(np.maximum(R0-x, 0.0))
    rho = (I(e[1:])-I(e[:-1]))/h
    # finite volume: (e^2 N_R)|faces = 4 pi rho R^2 N h ; outer: N = 1 - u/R  -> N_R = (1-N)/R
    from scipy.linalg import solve_banded
    d = np.zeros(n); up = np.zeros(n); lo = np.zeros(n); b = np.zeros(n)
    w = e[1:-1]**2/h; vol = (e[1:]**3-e[:-1]**3)/3
    d[:-1] -= w; up[1:] += w; d[1:] -= w; lo[:-1] += w
    d -= 4*np.pi*rho*vol
    g = e[-1]**2/(e[-1]+0.5*h)*1.0; d[-1] -= g; b[-1] -= g     # outer flux = L^2 (1-N)/L ~ with half cell
    N = solve_banded((1, 1), np.array([up, d, lo]), b)
    k = int(np.floor(R0/h)); sl = np.diff(N)/h
    # one-sided slopes two cells off the sheet, largest second difference, and slope jump over the sheet's cell
    jump = sl[k+1]-sl[k-2]; curv = np.max(np.abs(np.diff(N, 2)))/h**2
    print('   h=%.2e N at sheet %.8f  slope change across 3 cells %.3e  (ratio for h/4: %s)  largest N'' %.3e'%(h, np.interp(R0, R, N), jump, '-' if last is None else '%.3f'%(last/jump), curv)); last = jump

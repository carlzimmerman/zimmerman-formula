"""TRN1B ripples.py: small ripples of calm charge at rest, from the slow equations.
By hand: d2 xi/dt2 = -grad(dPhi + dy); lap dPhi = 4 pi G drho; div[ (dP/dh) . grad dy ] = -drho, where D = h/(1+h), h = push/a0:
  along the push dD/dh = 1/(1+h)^2, across it D/h = 1/(1+h).  With c = cos(angle of k to the push):
  w^2 = 4 pi G rho [ 1/m - 1 ],  m = c^2/(1+h)^2 + (1-c^2)/(1+h).      No k in it: every wavelength has the same rate, so there is no speed of sound.
Lowest (k across the push): w^2 = 4 pi G rho h.  Highest (along): 4 pi G rho (2h + h^2)."""
import numpy as np
def m_(c2, h): return c2/(1+h)**2+(1-c2)/(1+h)
def w2(c2, h): return 1/m_(c2, h)-1                       # in units of 4 pi G rho
def push(rho, h0, n, L):
    """solves div P = rho - mean for the full nonlinear law on a periodic square, with an even push h0 along x beside it; 4 pi G = a0 = 1. Returns the push field"""
    k = 2*np.pi*np.fft.fftfreq(n, L/n); kx, kz = np.meshgrid(k, k, indexing='ij'); nyq = np.pi*n/L*.999; kx = np.where(abs(kx) > nyq, 0, kx); kz = np.where(abs(kz) > nyq, 0, kz); F, iF = np.fft.fft2, lambda f: np.real(np.fft.ifft2(f)); y = np.zeros((n, n)); s = rho-rho.mean(); c = 1/(1+h0)
    for it in range(400):
        Y = F(y); hx = h0-iF(1j*kx*Y); hz = -iF(1j*kz*Y); H = np.hypot(hx, hz); r = s-iF(1j*kx*F(hx/(1+H))+1j*kz*F(hz/(1+H)))
        if np.abs(r).max() < 1e-12: break
        y = y+iF(F(r)/np.maximum(kx**2*c*c+kz**2*c, 1e-9)*(np.abs(kx)+np.abs(kz) > 0))
        y -= y.mean()
    return hx, hz, it
if __name__ == '__main__':
    n, L = 64, 1.
    print('known answers: rate^2 of a planted ripple (whole nonlinear push solved, amplitude 1e-3 of rho), over the formula')
    for h0 in (.1, .27, 1.):
        for a, b in ((1, 0), (0, 1), (1, 1), (2, 1), (4, 0), (0, 5), (3, 6)):
            x = np.arange(n)/n*L; X, Z = np.meshgrid(x, x, indexing='ij'); ph = 2*np.pi*(a*X+b*Z); eps = 1e-3; rho0 = .2; d = eps*rho0*np.cos(ph); hx, hz, it = push(rho0+d, h0, n, L); k = 2*np.pi*np.hypot(a, b); u = np.array([a, b])/np.hypot(a, b)
            pushk = u[0]*(hx-h0)+u[1]*hz; am = 2*(pushk*np.sin(ph)).mean(); grav = -d; gk = -eps*rho0/k      # gravity's pull along k: -4 pi G drho/k sin
            rate = k*(am+gk)/(eps*rho0)*rho0                                                            # d2(drho)/dt2 = -rho0 div a = -rate drho
            print('  push/a0 %.2f, waves (%d,%d): %.5f of the formula, w^2/(4 pi G rho) = %.4f' % (h0, a, b, rate/rho0/w2(u[0]**2, h0), rate/rho0))
    # the drag on a weight moving through cold charge at rest, across the push: 2 pi x the count of ripples it can feed
    print('\ndrag on a clump of size a (bell-shaped) moving across the push at speed V, over 4 pi G^2 M^2 rho / V^2; w_lo = lowest rate')
    def drag(s, h):
        """s = V/(w_lo a)"""
        u = (np.arange(4000)+.5)/4000; f = (np.arange(64)+.5)/64*np.pi/2; U, Fi = np.meshgrid(u**3, f, indexing='ij'); jac = 3*u[:, None]**2; c2 = (1-U**2)*np.cos(Fi)**2; ka = np.sqrt(w2(c2, h)/h)/(U*s); return (np.exp(-ka**2)/U*jac).mean()   # W = exp(-(k a)^2/2), squared
    for h in (.1, .27):
        print('  push/a0 %.2f: ' % h+', '.join('V/(w a) %g: %.3g' % (s, drag(s, h)) for s in (.1, .3, 1, 3, 10, 30, 100, 300)))
    d1, d2 = drag(100, .27), drag(300, .27); print('  known answer: grows by ln 3 = %.3f from 100 to 300: %.3f' % (np.log(3), d2-d1))
    print('\nWhat this says at the last ring (round part, 4 pi G rho = V^2/R^2, push = 0.2 a0): lowest rate %.2f, highest %.2f of the turning rate V/R. A pattern of two arms turning with the gas shakes the charge at 2.00.' % (np.sqrt(.2), np.sqrt(.44)))

"""a_layer_run.py : checks, then cases (i) and (ii), three grids, four draws. i, ii: Gaussian bumps in the pull;
iM, iiM: Gaussian mass sheets (the pull steps across them)."""
import sys, time, numpy as np
from a_layer import *
def report(case, N, seed=1, g0=0.12, low=True):
    t = time.time(); s = Layer(make(case, N, g0, seed)); s.prepare()
    wf, Vf = s.eig(False); wl, Vl = s.eig(True)
    lo = s.eig(True, 'SA', tol=1e-3)[0][0] if low else np.nan
    nz = int((np.sign(s.v0) != np.sign(np.roll(s.v0, 1))).sum())
    b = Vl[:, 0]; k = 2*np.pi*np.fft.rfftfreq(N, s.dx); pw = np.abs(np.fft.rfft(b))**2; kbar = (pw*k).sum()/pw.sum()
    print(f"{case:3s} draw {seed} dx {s.dx:4.2f} | l {s.l.min():5.1f}..{s.l.max():5.1f}, zeros {nz:2d} | 1+lam frozen {1+wf[0]:8.4f} live {1+wl[0]:8.4f} ratio {(1+wl[0])/(1+wf[0]):7.4f} | lowest lam {lo:9.5f} | 1/k of top wave {1/kbar:6.1f} pc | {time.time()-t:4.0f} s", flush=True)
if __name__ == '__main__':
    N = 600; s = Layer(0.12*np.ones(N)); s.prepare(); w, _ = s.eig()
    print("uniform 0.12: 1+lam %.6f, closed form %.6f" % (1 + w[0], 1 + 0.5*Wpp(0.12)*np.exp(-(s.l[0]*2*np.pi/6000)**2)), flush=True)
    x = grid(1500); u = 0.5 + bump(x, 3000., 60., 0.6) ; s = Layer(u, Xc=0.5); s.prepare()
    b = np.exp(-((x - 2900)/400)**2)*np.cos(x/150.); q = (b*s.Hop(b)).sum()*s.dx; qf = (b*s.Hop(b, False)).sum()*s.dx; e0 = s.energy(u); l20 = s.F(s.C(u))
    for e in (3e-2, 1e-2, 3e-3):
        print("E differences /4 live %.8f (by hand %.8f), frozen %.8f (by hand %.8f), step %g" % (0.5*0.5*(s.energy(u + e*b) + s.energy(u - e*b) - 2*e0)/e**2, q,
              0.5*0.5*(s.energy(u + e*b, l20) + s.energy(u - e*b, l20) - 2*e0)/e**2, qf, e), flush=True)
    # the extra key term: dE/du = 2 K' c + C[(l^2)' J], against differences of E
    g = (s.energy(u + 1e-5*b) - s.energy(u - 1e-5*b))/2e-5
    c = P(s.v0).astype(complex); t0 = sum(ck*M.solve(c, 'T') for ck, M in zip(CK, s.LU)).real
    print("first variation %.9f by differences, %.9f law + key term, %.9f without the key term" % (g, 2*s.dx*(b*(t0 + s.C(s.F1*s.J0))).sum(), 2*s.dx*(b*t0).sum()), flush=True)
    for case in ('i', 'iM'):
        for N in (1500, 3000, 6000): report(case, N, low=(N < 6000))
    for case in ('ii', 'iiM'):
        for sd in range(1, 9): report(case, 3000, sd)
        for sd in (2, 3):
            for N in (1500, 6000): report(case, N, sd)
    # short waves only: top lambda among waves shorter than 2 pi/kc (sharp cut), live and frozen
    for case, sd in (('ii', 3), ('iiM', 4)):
        s = Layer(make(case, 6000, 0.12, sd)); s.prepare(); kk = 2*np.pi*np.fft.rfftfreq(6000, s.dx)
        for lam in (2000., 500., 200., 100., 50., 20., 10., 5.):
            hp = lambda b: np.fft.irfft(np.fft.rfft(b)*(kk > 2*np.pi/lam), n=6000)
            print(f"{case} draw {sd} waves shorter than {lam:6.0f} pc: 1+lam frozen {1+s.eig(False, hp=hp)[0][0]:9.5f} live {1+s.eig(True, hp=hp)[0][0]:9.5f}  lowest live {s.eig(True, 'SA', hp=hp, tol=1e-4)[0][0]:9.5f}", flush=True)

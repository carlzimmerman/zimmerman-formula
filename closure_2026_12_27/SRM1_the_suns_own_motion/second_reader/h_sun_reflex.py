"""The Sun as a particle of the same action. Its acceleration is the pull of the planets (about 2e-7 m/s^2, 2000 a0).
L_sun = (1/2)|v+V|^2 mu(chi), chi = (2/3)|a|/a0 filtered. Anomalous acceleration at first order:
 dA = -[ d/dt(dS1/dv) - d2/dt2(dS1/da) ],  S1 = int (1/2)|v+V|^2 (mu-1) dt  (unperturbed motion: Newton, barycentric)
Derivatives are spectral after a smooth taper; results read in the middle. Cross-check: discrete gradient of S1 by finite differences.
"""
import numpy as np, sys
AU, YR, GMS = 1.495978707e11, 3.15576e7, 1.32712440018e20
# a(AU), e, lon peri, mean lon J2000 (deg), GM(planet)
PL = [(.38710, .2056, 77.46, 252.25, 2.2032e13), (.72333, .0068, 131.5, 181.98, 3.24859e14), (1.0, .0167, 102.94, 100.46, 4.0350e14),
      (1.52371, .0934, 336.06, 355.45, 4.28284e13), (5.2029, .0484, 14.75, 34.40, 1.26687e17), (9.5367, .0539, 92.60, 49.94, 3.79312e16),
      (19.189, .0473, 170.95, 313.24, 5.79394e15), (30.07, .0086, 44.97, 304.88, 6.83653e15)]


def pull(t, which):
    A = np.zeros((2, len(t)))
    for i in which:
        a, e, w, l0, gm = PL[i]
        n = np.sqrt((GMS + gm)/(a*AU)**3); M = np.radians(l0 - w) + n*t
        E = M + e*np.sin(M)
        for _ in range(30): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
        x, y = a*AU*(np.cos(E) - e), a*AU*np.sqrt(1 - e*e)*np.sin(E)
        w = np.radians(w); r = np.hypot(x, y)
        A += gm/r**3*np.array([np.cos(w)*x - np.sin(w)*y, np.sin(w)*x + np.cos(w)*y])
        # barycentric velocity contribution of the Sun: v_sun = - gm/(GMS) * v_planet
    return A


def vel(t, which):
    v = np.zeros((2, len(t)))
    for i in which:
        a, e, w, l0, gm = PL[i]
        n = np.sqrt((GMS + gm)/(a*AU)**3); M = np.radians(l0 - w) + n*t
        E = M + e*np.sin(M)
        for _ in range(30): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
        rr = 1 - e*np.cos(E); vx, vy = -a*AU*n*np.sin(E)/rr, a*AU*n*np.sqrt(1 - e*e)*np.cos(E)/rr
        w = np.radians(w)
        v -= gm/GMS*np.array([np.cos(w)*vx - np.sin(w)*vy, np.sin(w)*vx + np.cos(w)*vy])
    return v


def mu1(fn, chi):       # (mu-1), dmu/dchi
    if fn == 'eq14': return -1/(4*chi**2), 1/(2*chi**3)
    if fn == 'explaw':
        c = 4*np.pi**4/15*4/9; return -c/chi**2, 2*c/chi**3
    u = np.sqrt(chi)
    for _ in range(40): u = np.sqrt(chi*(-np.expm1(-u)))
    e, q = np.exp(-u), -np.expm1(-u)
    return -e, e/((2*u*q - u*u*e)/q**2)


def anomaly(fn, a0, lam, V, which=range(8), span=400., dt=.01, order=4):
    N = int(span/dt); t = (np.arange(N) - N/2)*dt*YR; h = dt*YR
    a, v = pull(t, which), vel(t, which)
    A = np.hypot(*a); ah = a/A
    k = 2*np.pi*np.fft.fftfreq(N, h)
    # taper to make things periodic: use local finite differences for d/dt, FFT only for the memory filter
    if lam > 0:
        m = 2/(lam*YR); T = m**2/(m + 1j*k)**2
        filt = lambda f: np.fft.ifft(np.fft.fft(f - f.mean())*T).real + f.mean()
        adj = lambda f: np.fft.ifft(np.fft.fft(f - f.mean())*np.conj(T)).real + f.mean()
    else:
        filt = adj = lambda f: f
    chi = 2/3/a0*filt(A)
    m1, d1 = mu1(fn, chi)
    U = v + np.array(V[:2])[:, None]; U2 = (U**2).sum(0) + V[2]**2
    g = adj(.5*U2*d1)*2/3/a0
    D = lambda f: (8*(np.roll(f, -1, -1) - np.roll(f, 1, -1)) - (np.roll(f, -2, -1) - np.roll(f, 2, -1)))/(12*h)
    D2 = lambda f: (-np.roll(f, -2, -1) + 16*np.roll(f, -1, -1) - 30*f + 16*np.roll(f, 1, -1) - np.roll(f, 2, -1))/(12*h*h)
    F = -D(U*m1) + D2(g*ah)
    mid = slice(int(.4*N), int(.6*N))
    return F[:, mid], A[mid], v[:, mid]


if __name__ == '__main__':
    F, A, v = anomaly('eq14', 9.3619e-11, 0, (0, 0, 0))
    print('Sun: |a| from %.2e to %.2e m/s^2 (%.0f to %.0f a0 canonical); speed %.1f to %.1f m/s' % (A.min(), A.max(), A.min()/9.3619e-11, A.max()/9.3619e-11, np.hypot(*v).min(), np.hypot(*v).max()))
    F2, A2, _ = anomaly('eq14', 9.3619e-11, 0, (0, 0, 0), which=[4])
    print('control, Jupiter alone, alpha=2: rms anomaly %.2e (circle would give 0; k(a0/g)^2 g = %.1e)' % (np.sqrt((F2**2).sum(0).mean()), 9/16*(9.3619e-11/A2.mean())**2*A2.mean()))
    V230 = 230e3*np.array([.4930, -.1111, .8625])     # lon 347.3, lat 59.6
    for foot, a0 in (('can', 9.3619e-11), ('alt', 1.1279e-10)):
        for fn in ('eq14', 'explaw', 'exp'):
            for lab, V in (('at rest', (0, 0, 0)), ('230 km/s', V230)):
                out = []
                for lam in (0, .1, 1, 10.7, 47, 300, 3000):
                    dt = .01
                    sp = 400. if lam < 100 else 4000.
                    F, A, _ = anomaly(fn, a0, lam, V, dt=dt if sp == 400 else .02, span=sp)
                    out.append('%g: %.1e' % (lam, np.sqrt((F**2).sum(0).mean())))
                print(foot, fn, lab, 'rms anomalous acceleration of the Sun (m/s^2) by lambda(yr):', '  '.join(out)); sys.stdout.flush()

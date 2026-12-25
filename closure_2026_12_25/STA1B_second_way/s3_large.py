"""Question 5. A plane ripple of any size of the slices, charges held, flat space, exact in slope v = dpi/dx and flux p.
S = - Int (1 - dpi/dtau) e dx dtau,  e = w(|P|) + (beta/2) kappa^2,  |P|^2 = X^2 + (Z+p)^2/(1-v^2),  kappa = d/dx [v/sqrt(1-v^2)],
mean p = 0 (Gauss), beta = lam/(8 pi G) in units a0 = 4 pi G = 1.  Lapse  n = 1 - dpi/dtau = C(tau)/(de/dp).
Energy = Int e dx: a sum of terms that are never negative.  x in units of the ripple (k=1)."""
import numpy as np, sys, time
from scipy.integrate import solve_ivp
from s2_halo import Einv, Dof, Fint, EPS, D0
N = int(sys.argv[1]) if len(sys.argv) > 1 else 48
x = 2*np.pi*np.arange(N)/N
ik = 1j*np.fft.rfftfreq(N, 1/N)
cut = np.abs(ik) > N/3
def d(f):
    F = np.fft.rfft(f)*ik; F[cut] = 0
    return np.fft.irfft(F, N)
def fil(f):
    F = np.fft.rfft(f); F[cut] = 0
    return np.fft.irfft(F, N)
def Ew(D):
    E = Einv(D)
    return E, E*D-Fint(E)                 # w = Int E dD
def run(E0, th, beta, av, ap, T):
    D = float(Dof(E0)); X, Z = D*np.cos(th), D*np.sin(th)
    def parts(y):
        v = d(y[:N]); q = Z+y[N:]; s = 1-v*v
        if s.min() <= 0: raise FloatingPointError
        P = np.sqrt(X*X+q*q/s); E, w = Ew(P)
        return v, q, s, P, E, w, s**-1.5, d(v/np.sqrt(s))
    def rhs(t, y):
        if time.time()-T0 > 45: raise TimeoutError
        v, q, s, P, E, w, G1, ka = parts(y)
        wp = E*q/(P*s); wv = E*q*q*v/(P*s*s)
        n = 1/wp; n = n/n.mean(); vd = -d(n)
        ed = d(n*wv)-d(G1*d(n*beta*ka))
        pd = (ed-wv*vd-beta*ka*d(G1*vd))/wp
        return np.concatenate([fil(1-n), fil(pd)])
    def en(y):
        v, q, s, P, E, w, G1, ka = parts(y)
        return (w+beta*ka*ka/2).mean(), abs(v).max(), (E*q/(P*s)).min(), abs(y[N:].mean()), P.min()
    T0 = time.time()
    y0 = np.concatenate([av*np.sin(x), ap*Z*np.cos(x)])
    rest = float(Ew(np.array(D))[1])
    def stop(t, y):
        try: return en(y)[2]/(E0*Z/D)-1e-3
        except FloatingPointError: return -1.
    stop.terminal = True
    try: s = solve_ivp(rhs, (0, T), y0, method='RK45', rtol=1e-7, atol=1e-9, events=stop, t_eval=np.linspace(0, T, 400))
    except FloatingPointError: return None, None
    except TimeoutError: return 'slow', None
    e = np.array([en(y) for y in s.y.T])
    return s, e/np.array([rest, 1, 1, 1, 1])
if __name__ == '__main__':
    todo = [(float(sys.argv[2]), float(sys.argv[3]))] if len(sys.argv) > 3 else ((0.3, 45.), (1., 45.), (10., 45.), (0.3, 80.))
    for E0, thd in todo:
        t = np.radians(thd); D = float(Dof(E0)); Dp = 1/(1+E0)**2+EPS
        s2, c2 = np.sin(t)**2, np.cos(t)**2; beta = E0*D
        K = E0/D*c2+s2/Dp; w2 = (beta+E0*D*s2)*K/(E0**2*s2); per0 = 2*np.pi/np.sqrt(w2)
        for av, ap in ((1e-3, 0), (0.1, 0), (0.3, 0), (0.6, 0), (0.0, 0.3), (0., 0.6), (0.9, 0), (0, 0.9)):
            s, e = run(E0, t, beta, av, ap, 6*per0)
            if s == 'slow':
                print(f"E={E0} angle={thd} slope {av} flux {ap}: not finished in 45 s", flush=True); continue
            if s is None:
                print(f"E={E0} angle={thd} slope {av} flux {ap}: slices turn null in a trial step", flush=True); continue
            a = (s.y[:N]*np.sin(x)[:, None]).mean(0)*2 if av else (s.y[N:]*np.cos(x)[:, None]).mean(0)
            zc = np.where(a[1:]*a[:-1] < 0)[0]
            tz = s.t[zc]-a[zc]*(s.t[zc+1]-s.t[zc])/(a[zc+1]-a[zc])
            per = 2*np.diff(tz).mean() if len(tz) > 1 else np.nan
            end = {0: 'to the end', 1: 'STOP lapse diverges', -1: 'STOP step size'}[s.status]
            print(f"E={E0} angle={thd} slope {av} flux {ap}: rule period {per0:.4f} measured {per:.4f}; ran {s.t[-1]/per0:.2f} of 6 ({end}); "
                  f"energy/rest start {e[0,0]:.5f} end {e[-1,0]:.5f}; largest slope {e[:,1].max():.3g}; least tangential pull/start {e[:,2].min()/(E0*np.sin(t)):.3g}; least |P| {e[:,4].min():.3f}", flush=True)

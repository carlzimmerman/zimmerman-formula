"""Exact phase mixing in a static spherical halo: every star is put at a random moment of its own radial orbit
(probability of radius r proportional to dr/v_r between its turning points).  No time steps, hence no numerical heating."""
import numpy as np
class PhiTab:
    def __init__(s, Phi, r1=1e-4, r2=3e7, n=40001):
        s.l1, s.l2, s.n = np.log(r1), np.log(r2), n; l = np.linspace(s.l1, s.l2, n); s.P = np.asarray(Phi(np.exp(l)), float); s.h = (s.l2-s.l1)/(n-1)
        s.Q = s.P*np.exp(l)                       # r*Phi is smoother to interpolate
    def __call__(s, r):
        x = (np.log(r)-s.l1)/s.h; i = np.clip(x.astype(np.int64), 0, s.n-2); f = x-i; return (s.Q[i]*(1-f)+s.Q[i+1]*f)/r
def turning(E, L, P, r0):
    """peri- and apocentre by bisection in ln r; r0 = a radius on the orbit"""
    f = lambda lr: E - P(np.exp(lr)) - 0.5*L*L*np.exp(-2*lr)      # = v_r^2/2
    l0 = np.log(r0); a = np.full_like(l0, np.log(1e-4)); b = l0.copy()
    for _ in range(60):
        m = 0.5*(a+b); k = f(m) > 0; b = np.where(k, m, b); a = np.where(k, a, m)
    rp = np.exp(b); a = l0.copy(); b = np.full_like(l0, np.log(2e7)); 
    for _ in range(60):
        m = 0.5*(a+b); k = f(m) > 0; a = np.where(k, m, a); b = np.where(k, b, m)
    return rp, np.exp(a)
def mix(r, vr, vt, P, rng, nth=200, chunk=20000):
    """returns new r, |v_r| (random sign), v_t, and the bound flag"""
    E = 0.5*(vr*vr+vt*vt)+P(r); L = r*vt; bound = E < -1e-6; R, VR = r.copy(), vr.copy()
    th = (np.arange(nth)+0.5)*np.pi/nth
    idx = np.where(bound)[0]
    for s in range(0, len(idx), chunk):
        j = idx[s:s+chunk]; rp, ra = turning(E[j], L[j], P, r[j])
        # r = exp(mid - half cos th) in ln r keeps small pericentres resolved
        A, B = np.log(rp), np.log(ra); mid, hf = 0.5*(A+B)[:, None], 0.5*(B-A)[:, None]
        rr = np.exp(mid-hf*np.cos(th)[None]); v2 = 2*(E[j][:, None]-P(rr.ravel()).reshape(rr.shape))-(L[j][:, None]/rr)**2
        dt = rr*hf*np.sin(th)[None]/np.sqrt(np.maximum(v2, 1e-12*np.abs(E[j])[:, None])); c = np.cumsum(dt, 1); c /= c[:, -1:]
        u = rng.random(len(j)); k = (c < u[:, None]).sum(1); k = np.minimum(k, nth-1); c0 = np.where(k > 0, c[np.arange(len(j)), np.maximum(k-1, 0)], 0.); c1 = c[np.arange(len(j)), k]
        t = (k + (u-c0)/np.maximum(c1-c0, 1e-300))*np.pi/nth; rn = np.exp(mid[:, 0]-hf[:, 0]*np.cos(t))
        v2 = 2*(E[j]-P(rn))-(L[j]/rn)**2; R[j] = rn; VR[j] = np.sqrt(np.maximum(v2, 0))*rng.choice([-1., 1.], len(j))
    return R, VR, L/R, bound
def stat(r, vr, vt, w, edges):
    """counts, sigma_r, one-dimensional sigma_t, effective number"""
    out = []
    for a, b in edges:
        k = (r >= a) & (r < b); ww = w[k]; W = ww.sum(); out.append((W, np.sqrt((ww*vr[k]**2).sum()/W), np.sqrt(0.5*(ww*vt[k]**2).sum()/W), W*W/(ww*ww).sum()))
    return np.array(out)

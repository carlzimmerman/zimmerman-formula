"""Vectorised leapfrog in a spherical potential given by M(r) (table), with importance weights."""
import numpy as np
from mwlib import G
class Acc:
    def __init__(s, Mfun, r1=1e-3, r2=1e5, n=60001):
        s.l1, s.l2 = np.log(r1**2), np.log(r2**2); s.n = n; l2 = np.linspace(s.l1, s.l2, n); r = np.exp(0.5*l2)
        s.t = np.asarray(G*Mfun(r)/r**3, float); s.h = (s.l2-s.l1)/(n-1)
    def k(s, r2):
        x = (np.log(r2)-s.l1)/s.h; np.clip(x, 0, s.n-1.001, out=x); i = x.astype(np.int32); f = x-i; return s.t[i]*(1-f)+s.t[i+1]*f
KMS = 1.0227121650537077e-3        # km/s in kpc/Myr
def run(X, V, acc, T, dt, snap=None, cb=None):
    """X (3,N) kpc, V (3,N) km/s; kick-drift-kick; T, dt in Myr"""
    n = int(round(T/dt)); h = dt*KMS
    kick = lambda X: -acc.k((X*X).sum(0))*X
    A = kick(X)
    for i in range(n):
        V += 0.5*h*A; X += h*V; A = kick(X); V += 0.5*h*A
        if cb and (i+1) % snap == 0: cb((i+1)*dt, X, V)
    return X, V
def place(r, vr, vt1, vt2, rng):
    """random directions; velocities along the local spherical axes"""
    N = len(r); mu = 2*rng.random(N)-1; ph = 2*np.pi*rng.random(N); st = np.sqrt(1-mu*mu)
    er = np.array([st*np.cos(ph), st*np.sin(ph), mu]); et = np.array([mu*np.cos(ph), mu*np.sin(ph), -st]); ep = np.array([-np.sin(ph), np.cos(ph), 0*ph])
    return r*er, vr*er+vt1*et+vt2*ep
def stats(X, V, w, edges):
    r = np.sqrt((X*X).sum(0)); vr = (X*V).sum(0)/r; v2 = (V*V).sum(0); vt2 = v2-vr*vr; out = []
    for a, b in edges:
        k = (r >= a) & (r < b); ww = w[k]; W = ww.sum(); m = (ww*vr[k]).sum()/W
        out.append((W, np.sqrt((ww*vr[k]**2).sum()/W-m*m), np.sqrt(0.5*(ww*vt2[k]).sum()/W), W**2/(ww**2).sum()))
    return np.array(out)
def lnslope(r, w, a, b):
    """maximum-likelihood power-law slope of the density between a and b"""
    k = (r >= a) & (r < b); L = np.log(r[k]); ww = w[k]; m = (ww*L).sum()/ww.sum(); A, B = np.log(a), np.log(b)
    from scipy.optimize import brentq
    f = lambda p: (1e-9 if abs(p) < 1e-9 else 0)+((B*np.exp(p*(B-A))-A)/(np.exp(p*(B-A))-1)-1/p if abs(p) > 1e-6 else 0.5*(A+B))-m
    p = brentq(f, -15, 15); return 3-p

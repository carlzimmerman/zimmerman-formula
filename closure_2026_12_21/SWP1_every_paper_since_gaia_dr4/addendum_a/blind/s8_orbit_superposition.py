"""Third method: orbit superposition (Schwarzschild).  A library of exact orbits in a given halo is weighted (weights >= 0) so that
the summed orbits have the wanted star counts in 44 shells and the wanted anisotropy (0.65) in each; then sigma_r is read off.
Neither the Jeans equation nor the distribution-function inversion is used."""
import time, warnings, numpy as np; warnings.filterwarnings("ignore", category=RuntimeWarning)
from scipy.optimize import nnls
from mwlib import *
from mixlib import PhiTab
import s6_mixing as S
from s7_stationary import Pot
beta = S.beta
EDG = np.exp(np.linspace(np.log(8.), np.log(1500.), 45)); MID = np.sqrt(EDG[1:]*EDG[:-1])
def library(M, Phi, nE=56, nL=14, nth=3000):
    P = PhiTab(Phi); rc = np.exp(np.linspace(np.log(1.5), np.log(4000.), nE)); et = np.linspace(0.02, 0.995, nL)
    vc = np.sqrt(G*M(rc)/rc); Ec = 0.5*vc**2+P(rc); Lc = rc*vc; F, A, B = [], [], []
    th = (np.arange(nth)+.5)*np.pi/nth
    for i in range(nE):
        L = et*Lc[i]; E = np.full(nL, Ec[i])
        f = lambda lr: E-P(np.exp(lr))-0.5*L*L*np.exp(-2*lr)
        a = np.full(nL, np.log(1e-4)); b = np.full(nL, np.log(rc[i]))
        for _ in range(60): m = .5*(a+b); k = f(m) > 0; b = np.where(k, m, b); a = np.where(k, a, m)
        lp = b.copy(); a = np.full(nL, np.log(rc[i])); b = np.full(nL, np.log(1e7))
        for _ in range(60): m = .5*(a+b); k = f(m) > 0; a = np.where(k, m, a); b = np.where(k, b, m)
        la = a.copy(); mid, hf = .5*(lp+la)[:, None], .5*(la-lp)[:, None]
        r = np.exp(mid-hf*np.cos(th)[None]); v2 = np.maximum(2*(E[:, None]-P(r.ravel()).reshape(r.shape))-(L[:, None]/r)**2, 0)
        dt = r*hf*np.sin(th)[None]/np.sqrt(np.maximum(v2, 1e-12)); dt /= dt.sum(1, keepdims=True); j = np.searchsorted(EDG, r)-1; ok = (j >= 0) & (j < 44)
        for q in range(nL):
            k = ok[q]; jj = j[q][k]; F.append(np.bincount(jj, dt[q][k], 44)); A.append(np.bincount(jj, dt[q][k]*v2[q][k], 44)); B.append(np.bincount(jj, dt[q][k]*0.5*(L[q]/r[q][k])**2, 44))
    return np.array(F).T, np.array(A).T, np.array(B).T
def solve(dens, lib):
    F, A, B = lib; m = np.array([np.trapezoid(np.exp(dens.lnrho(q)-dens.lnrho(50.))*q**3, np.log(q)) if hasattr(np, 'trapezoid') else np.trapz(np.exp(dens.lnrho(q)-dens.lnrho(50.))*q**3, np.log(q)) for q in (np.exp(np.linspace(np.log(a), np.log(b), 41)) for a, b in zip(EDG[:-1], EDG[1:]))])
    s2 = (A.sum(1)/F.sum(1)); X = np.vstack([F/m[:, None], (B-(1-beta)*A)/(m*s2)[:, None]]); y = np.concatenate([np.ones(44), np.zeros(44)])
    n = F.sum(0)+1e-12; X = X/np.abs(X).max(0, keepdims=True).clip(1e-12); sc = np.abs(np.vstack([F/m[:, None], (B-(1-beta)*A)/(m*s2)[:, None]])).max(0).clip(1e-12)
    # a little smoothing: keep the residual negligible, choose among solutions by a small ridge on the scaled weights
    lam = 1e-4; Xr = np.vstack([X, lam*np.eye(X.shape[1])]); yr = np.concatenate([y, np.zeros(X.shape[1])]); w, _ = nnls(Xr, yr, maxiter=20000); w = w/sc
    N = F@w; res = np.abs(N/m-1).max(); an = 1-(B@w)/(A@w); return np.sqrt(A@w/N), res, an
if __name__ == '__main__':
    t0 = time.time(); sel = (MID > 28) & (MID < 165); r = MID[sel]
    obs = sig_at(S.form, S.mw0.M, beta, r)                                 # the paper model's dispersion profile (stand-in for the data)
    lib = library(S.mw0.M, S.mw0.Phi)
    s, res, an = solve(S.form, lib); print(f'paper halo, paper density: counts matched to {res:.1e}, anisotropy {an[sel].min():.3f} to {an[sel].max():.3f}; sigma_r / Jeans value: mean {np.mean(s[sel]/obs):.4f}, scatter {np.std(s[sel]/obs):.4f}', flush=True)
    s, res, an = solve(S.src, lib); jj = sig_at(S.src, S.mw0.M, beta, r); print(f'paper halo, source density: counts matched to {res:.1e}; sigma_r / Jeans value: mean {np.mean(s[sel]/jj):.4f}, scatter {np.std(s[sel]/jj):.4f}')
    i50 = np.argmin(np.abs(r-50)); print(f'   so in the paper\'s halo the source density gives sigma_r({r[i50]:.0f}) = {s[sel][i50]:.1f} instead of {obs[i50]:.1f} km/s;  ratio squared {(s[sel][i50]/obs[i50])**2:.3f}', flush=True)
    pf = Pot(S.Mfree); out = []
    for x in (0.9, 1.0, 1.1):
        lb = library(lambda q: S.Mfree(q)*x, lambda q: pf(q)*x); s, res, an = solve(S.src, lb); q = np.log(s[sel]/obs); near = (r > 38) & (r < 66); out.append((x, q[near].mean(), q.mean())); print(f'free-shape halo x {x:.1f} (M50 {x*float(S.Mfree(50.))/1e11:.3f}e11), source density: counts matched to {res:.1e}; ln(sigma_r/observed) 38-66 kpc {q[near].mean():+.4f}, 28-165 kpc {q.mean():+.4f} (scatter {q.std():.4f})', flush=True)
    o = np.array(out)
    for c, nm in ((1, '38-66 kpc'), (2, '28-165 kpc')):
        x0 = np.interp(0, o[:, c], o[:, 0]); print(f'   dispersions matched ({nm}) for x = {x0:.3f}: M50 = {x0*float(S.Mfree(50.))/1e11:.3f}e11, {100*(x0*float(S.Mfree(50.))/float(S.mw0.M(50.))-1):+.1f}% against the paper\'s model')
    print(f'{time.time()-t0:.0f} s')

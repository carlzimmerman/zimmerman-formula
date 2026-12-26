"""WBM21: WBM20's sum with the hidden share set free for every kind of star (Gaia's faint signs, brightness), so that pairs with and without signs are no longer given one number.
Kinds are made from RUWE (worse star) and distance, never from the pair's speed. Same tables as WBM20.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "WBM20_companion_census"))
from wbm20_read import *
HERE = Path(__file__).resolve().parent; OUT21 = O20.parent / "wbm21"
import os; ANG = float(os.environ.get("WBM21_ANG", 0))              # addendum A1: pairs closer than this on the sky [arcsec], and pairs with RUWE 1.10 and over, are left out of the fit
if ANG: OUT21 = OUT21 / "a1"; OUT21.mkdir(parents=True, exist_ok=True)
REDGE = (0, 1.02, 1.05, 1.10, 9)


def bright(D): MG = HD.RC1.MG_of_mass(np.stack([D["M1"], D["M2"]], 1)); return MG.max(1) + 5 * np.log10(D["d"] / 10)


def share(f, F): return f * F / (1 - F + f * F)                      # a kind of star multiplies the ODDS of a hidden star, so no share passes 1


def kinds(Ds, J, how="full+brightness"):
    """what the odds of a hidden star may depend on: columns Z (no set), and a class number for counting the fast pairs"""
    r = np.concatenate([R18.ruwes(k, D) for k, D in Ds.items()]); s = np.digitize(r, REDGE) - 1; ld = np.log(J["d"] / 250); one = np.eye(4)[s][:, 1:3 if ANG else 4]; far = np.digitize(J["d"], (180, 300))
    Z = {"set": np.zeros((len(r), 0)), "signs": one, "signs+distance": np.c_[one, ld], "full": np.c_[one, ld, one * ld[:, None]], "full+brightness": np.c_[one, ld, one * ld[:, None], np.concatenate([bright(D) for D in Ds.values()]) / 2 - 7.5]}[how]; return Z, s * 3 + far


def fit21(D, Zk, y, u, B, T, NL, use=None, uc=UC, beta=None, free_m=True, sigc=SIGC, sigf=SIGF, full=False):
    """WBM20's fit with the odds of a hidden star = census x exp(a_set + Z z), Z from `kinds` (signs, distance, both together). One mass scale A a set. Fast pairs (UL to UT, no bound pair reaches there) are counted by set, sign and distance: Poisson, with one common error sigf a set for the mix of orbits. All at once, Gauss-Newton. p = beta, m, c, A (sets), a (sets), z (kinds), h (sets, the common errors)"""
    j = UCS.index(uc); lm = np.log(D["M"] / 1.4); ls = np.log(D["s"] / 2); o = np.isfinite(y) & np.isfinite(u) & ((ANG == 0) | ((D["s"] * 1000 >= ANG * D["d"]) & (Zk[1] < 9))); o = o if use is None else o & use; G = np.unique(D["grp"][o]); ng = len(G); gi = np.searchsorted(G, np.clip(D["grp"], G[0], G[-1])); (Z, cl), nr = Zk, 100
    eg = np.eye(ng); X = np.concatenate([eg[gi], Z], 1); nx = X.shape[1]; key = gi * nr + cl; KN, ki = np.unique(key[o], return_inverse=True); nq = len(KN); kk = np.full(len(y), 0); kk[o] = ki; kg = KN // nr
    p = np.r_[.4 if beta is None else beta, 0., 0., np.ones(ng), np.full(ng, .3), np.zeros(nx - ng), np.zeros(ng)]; P0_ = np.zeros(len(p)); S0 = np.full(len(p), np.inf); S0[2] = sigc; S0[-ng:] = sigf; S0[3 + 2 * ng:3 + ng + nx] = 2.; S0[3 + ng:3 + 2 * ng] = 2.; on = np.ones(len(p), bool); on[0] = beta is None; on[1] = free_m; ix = slice(3 + ng, 3 + ng + nx)
    for it in range(16):
        A = np.clip(p[3:3 + ng][gi], .7, 1.6); F = np.clip(np.clip(mix(T["F"], p[0]), 1e-4, .9) * np.exp(np.clip(p[2], -.6, .6) * ls), 0, .95); phi = np.exp(np.clip(X @ p[ix], -4, 4)); S_ = share(phi, F); dS = S_ * (1 - S_); dc = dS * ls / (1 - F)       # dS by log odds; F s^c changes the odds by 1/(1-F)
        q = o & (u < uc * np.sqrt(A)); lam = A[q] * (1 + p[1] * lm[q]); base = NL[q] * (1 + p[0] * B[q]); st = np.clip(mix(T["st"][:, j], p[0]), .3, 1)[q]; dn = 1 - S_[q] * (1 - st); hs = mix(T["h"][:, j], p[0])[q] * st; hh = hs * S_[q] / dn; dh = hs / dn ** 2; sd = np.sqrt((lam * base) ** 2 * .95 + 1.6 * np.abs(hh) + 1e-6)
        J = np.concatenate([np.stack([lam * NL[q] * B[q], A[q] * lm[q] * base, dh * dc[q]], 1), eg[gi[q]] * ((1 + p[1] * lm[q]) * base)[:, None], X[q] * (dh * dS[q])[:, None], np.zeros((q.sum(), ng))], 1); r = y[q] - lam * base - hh; W_ = J / sd[:, None]; K = W_.T @ W_; g = W_.T @ (r / sd)
        x = u / np.sqrt(A); t = o & (x >= UL) & (x < UT); tt = np.maximum(mix(T["t"], p[0]), 1e-9) * o; add = lambda w: np.bincount(kk[o], w[o], nq); n = add(t * 1.); eh = np.exp(p[-ng:])[kg]; mu = add(tt * S_) * eh + 1e-9
        H = np.zeros((nq, len(p))); H[:, 2] = add(tt * dc) * eh
        for l in range(nx): H[:, 3 + ng + l] = add(tt * dS * X[:, l]) * eh
        H[:, -ng:] = eg[kg] * mu[:, None]; K += (H / mu[:, None]).T @ H; g += H.T @ ((n - mu) / mu); K[np.diag_indices(len(p))] += S0 ** -2; g += (P0_ - p) * S0 ** -2
        C = np.linalg.pinv(K[np.ix_(on, on)]); d = np.zeros(len(p)); d[on] = C @ g[on]; p = p + (np.clip(d, -.7, .7) if it < 8 else d)
    e = np.zeros(len(p)); e[on] = np.sqrt(np.diag(C)); return (p, e, dict(n=n, mu=mu, keys=KN, ng=ng, nx=nx, phi=phi), q, r / sd) if full else (p, e)

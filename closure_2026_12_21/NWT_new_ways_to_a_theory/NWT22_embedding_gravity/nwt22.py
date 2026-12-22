"""NWT22: Regge-Teitelboim embedding gravity. Units c = 1, H = 1 unless said. Signature (-,+,+,+). K = 8 pi G.
MUTATE=tau  : sign of the embedding stress flipped in the symbol (the breaker named in CANDIDATES.md)
MUTATE=times: E2 is handed E3's bulk (six time-like normals), a round crumple at rest and an embedding share of 0.10 (DEPARTURES D2)"""
import os, sys
import numpy as np, mpmath as mp
mp.mp.dps = 34
MUT = os.environ.get("MUTATE", "")
rng = np.random.default_rng(22)
ETA = np.diag([-1., 1, 1, 1]); D3 = np.eye(3)
IJ = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]; W = np.array([1, 1, 1, 2, 2, 2.])
SHARE = 5.41 / 6.41
ok = []
def check(name, c): ok.append(bool(c)); print(f"  control {name}: {'PASS' if c else 'FAIL'}")

def Q(a, b, k, tr=np):  # bilinear form of the linearised Einstein operator, k and a, b with lower indices
    ku = ETA @ k; k2 = k @ ku; au = ETA @ a @ ETA; ta = np.trace(ETA @ a); tb = np.trace(ETA @ b)
    va = a @ ku; vb = b @ ku
    return k2 * np.sum(au * b) - 2 * va @ ETA @ vb + ta * (ku @ vb) + tb * (ku @ va) - k2 * ta * tb

def symbol_coeffs(b, N, tau, K, n):
    """P(w) = A w^2 + B w + C from three exact evaluations; b[A] normal forms, N signs, tau upper indices"""
    m = len(b)
    def P(w):
        k = np.array([-w, *n]); M = np.array([[Q(b[i], b[j], k) for j in range(m)] for i in range(m)])
        s = -1 if MUT == "tau" else 1
        return M + s * K * (k @ tau @ k) * np.diag(N)
    p0, pp, pm = P(0.), P(1.), P(-1.)
    return (pp + pm) / 2 - p0, (pp - pm) / 2, p0

def roots(b, N, tau, K, n, prec=True):
    A, B, C = symbol_coeffs(b, N, tau, K, n); m = len(A)
    if not prec: return np.roots([A[0, 0], B[0, 0], C[0, 0]])
    Ai = mp.matrix(A.tolist()) ** -1; X = -(Ai * mp.matrix(C.tolist())); Y = -(Ai * mp.matrix(B.tolist()))
    Z = mp.zeros(2 * m)
    for i in range(m):
        Z[i, m + i] = 1
        for j in range(m): Z[m + i, j] = X[i, j]; Z[m + i, m + j] = Y[i, j]
    return np.array([complex(e) for e in mp.eig(Z, left=False, right=False)])

def quartic(atoms=9):
    v = rng.normal(size=(atoms, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; c = rng.uniform(.3, 1, atoms)
    return np.einsum('a,ai,aj,ak,al->ijkl', c, v, v, v, v)
ISO = (np.einsum('ij,kl->ijkl', D3, D3) + np.einsum('ik,jl->ijkl', D3, D3) + np.einsum('il,jk->ijkl', D3, D3)) / 15

def background(S4, l, sign, rho_b, rho_t, K, v0, tide=0., H=1.):
    """six normals; b_ij with Gram matrix sign*S4/l^2 + curvature part; b_00 from Gauss; tau^ij from (RT)"""
    E = rng.normal(size=(3, 3)); E = (E + E.T) / 2; E -= D3 * np.trace(E) / 3; E *= tide
    r = K * (rho_b + rho_t) / 6                      # R_0i0j = r delta + E  (dust-dominated: 4 pi G rho / 3)
    h2 = K * (rho_b + rho_t) / 3                     # R_ijkl = h2 (dd - dd) + tidal part
    R = h2 * (np.einsum('ik,jl->ijkl', D3, D3) - np.einsum('il,jk->ijkl', D3, D3))
    R = R + np.einsum('ik,jl->ijkl', D3, E) + np.einsum('jl,ik->ijkl', D3, E) - np.einsum('il,jk->ijkl', D3, E) - np.einsum('jk,il->ijkl', D3, E)
    T = (np.einsum('ikjl->ijkl', R) + np.einsum('iljk->ijkl', R)) / 3 * (-1)
    G4 = sign * S4 / l ** 2 + T
    if np.abs(np.einsum('ikjl->ijkl', G4) - np.einsum('iljk->ijkl', G4) - R).max() > 1e-6 * np.abs(R).max():
        G4 = sign * S4 / l ** 2 - T
    G6 = np.array([[G4[i, j, k, q] for (k, q) in IJ] for (i, j) in IJ])
    lam, V = np.linalg.eigh(G6); N = np.sign(lam); vec = V * np.sqrt(np.abs(lam))     # vec[pair, A]
    bij = np.zeros((6, 3, 3))
    for p, (i, j) in enumerate(IJ): bij[:, i, j] = bij[:, j, i] = vec[p]
    dot = lambda x, y: np.tensordot(x * N.reshape((6,) + (1,) * (x.ndim - 1)), y, (0, 0))
    b0i = np.zeros((6, 3))
    if v0 > 0:                                       # b_0j.b_ik - b_0k.b_ij = 0
        rows = []
        for i in range(3):
            for (j, k) in [(0, 1), (0, 2), (1, 2)]:
                m = np.zeros((6, 3)); m[:, j] += N * bij[:, i, k]; m[:, k] -= N * bij[:, i, j]; rows.append(m.ravel())
        rows = np.array(rows); _, s, vt = np.linalg.svd(rows); rank = int((s > 1e-10 * s[0]).sum()); ns = vt[rank:]
        x = ns.T @ rng.normal(size=len(ns)); b0i = (x / np.linalg.norm(x) * v0).reshape(6, 3)
    rhs = r * D3 + E + dot(b0i, b0i)
    b00 = np.linalg.solve(vec * N, np.array([rhs[i, j] for (i, j) in IJ]))
    tp = np.linalg.solve((vec * W[:, None]).T, -rho_t * b00)
    tau = np.zeros((4, 4)); tau[0, 0] = rho_t
    for p, (i, j) in enumerate(IJ): tau[1 + i, 1 + j] = tau[1 + j, 1 + i] = tp[p]
    b = np.zeros((6, 4, 4)); b[:, 0, 0] = b00; b[:, 0, 1:] = b0i; b[:, 1:, 0] = b0i; b[:, 1:, 1:] = bij
    err = max(np.abs(np.einsum('mn,amn->a', tau, b)).max() / (rho_t * np.abs(b00).max()),
              np.abs(dot(b00, bij) - rhs).max(), np.abs(np.einsum('ikjl->ijkl', dot(bij, bij)) - np.einsum('iljk->ijkl', dot(bij, bij)) - R).max() * l ** 2)
    return b, N, tau, vec, err

def pair(b, N, tau, vec, K, n):
    """slow pair: (g - beta)^2 = eps (g + beta), g = Gamma^2/k^2"""
    e = np.linalg.solve(vec * N, np.array([n[i] * n[j] for (i, j) in IJ])); e2 = np.sum(N * e * e)
    s = -1 if MUT == "tau" else 1
    return np.sum(N * e * b[:, 0, 0]), s * K * tau[0, 0] * e2 / 2
def pair_rate(beta, eps):
    g = np.roots([1, -(2 * beta + eps), beta ** 2 - eps * beta]).astype(complex); return np.sqrt(g).real.max()
def unit(): n = rng.normal(size=3); return n / np.linalg.norm(n)

print("== controls"); k = rng.normal(size=4); xi = rng.normal(size=4); hh = rng.normal(size=(4, 4)); hh = hh + hh.T
check("Q vanishes on coordinate changes", abs(Q(np.outer(k, xi) + np.outer(xi, k), hh, k)) < 1e-10)
b, N, tau, vec, err = background(quartic(), .01, 1, 1, 0.5, 3., 0.)
A = roots(np.where(np.arange(16).reshape(4, 4) % 4 * 0 == 0, b, b) * 1. * np.array([[0] + [0] * 3] + [[0, 1, 1, 1]] * 3), N, tau * 0, 3., unit())
A = np.sort_complex(A); check("tau -> 0, resting surface: waves at c, the rest at zero", sum(abs(abs(A) - 1) < 1e-6) == 4 and sum(abs(A) < 1e-3) == 8); print('    largest of the eight zeros (a fourfold root, so rounding to the power 1/4):', '%.1e' % np.sort(abs(A))[7])

print("== test 1, E1: the symmetric surface. a^4 rho_t sqrt(rho_total) = C")
for era, m in (("radiation", 4), ("matter", 3)):
    s = 4 - m / 2; print(f"  {era}: rho_t ~ a^-{s:g}, w = {s/3-1:+.4f}  (dust needs a^-3, w = 0)")
print("  WORD E1: FAILS AT test 1 (not dust); rescue E2")
def e1(q, H2, rho, p, K):                             # one normal: b_ij = H delta, b_00 = q H (Gauss)
    H = H2 ** .5; b = np.zeros((1, 4, 4)); b[0, 1:, 1:] = H * D3; b[0, 0, 0] = q * H
    return np.roots([6 * H2 + K * rho, 0, H2 * (4 * q - 2) + K * p]), roots(b, np.ones(1), np.diag([rho, p, p, p]), K, np.array([0, 0, 1.]), prec=False)
for nm, q, w in (("radiation", 1., -1 / 3), ("matter", .5, -1 / 6)):
    x, y = e1(q, 1., .01, w * .01, 3.); check(f"E1 {nm}, general symbol = hand formula", np.allclose(np.sort_complex(x), np.sort_complex(y))); print("    omega/k =", np.round(x, 4))

print("== test 1, E2: crumpled surface; H l = 0.01; embedding share of matter", round(SHARE, 4))
sg, sh = (-1, .10) if MUT == "times" else (1, SHARE)
K = 3.
b, N, tau, vec, err = background(ISO * 15 * 2 / 5, .01, sg, 1 - sh, sh, K, 0.)
beta, eps = pair(b, N, tau, vec, K, np.array([0, 0, 1.]))
w = tau[3, 3] / tau[0, 0]; print(f"  isotropic crumple: w = {w:.4e}, -H^2 l^2/4 = {-1e-4/4:.4e}; beta/eps = {beta/eps:.4f}; rate = {pair_rate(beta,eps)/.01:.4f} k l H")
RATE = pair_rate(beta, eps) / .01
H3 = 67.4 * (.3153 * 64 + .6847) ** .5; lmax = 2 * 13 / H3
print(f"  |w|^(1/2) c <= 13 km/s at z = 3 needs l <= {lmax*1e3:.0f} kpc; any smaller l passes. Amount rho_t a^3 = a function of place: FREE START")
print("== test 2, E2: twelve roots of the full symbol")
worst = 1e9; bad = 0; n_all = 0; dev = []; errs = []
for v0, tide in ([(0., 0.)] if MUT == 'times' else ((0., 0.), (0., .3), (1., 0.), (1., .3), (.1, .3))):
    gr = []
    for _ in range(40):
        b, N, tau, vec, err = background(ISO * 6 if MUT == 'times' else quartic(), .01, sg, 1 - sh, sh, K, v0, tide); errs.append(err)
        if (N != sg).any(): continue
        n = unit(); G = np.abs(roots(b, N, tau, K, n).imag).max(); be, ep = pair(b, N, tau, vec, K, n)
        gr.append(G); n_all += 1; bad += G < 1e-4
        if v0 == 0: dev.append(G / pair_rate(be, ep) - 1 if pair_rate(be, ep) > 1e-4 else 0)
    print(f"  b_0i = {v0} H, tide {tide}: {len(gr)} backgrounds, growth rate/k: min {min(gr):.2e} median {np.median(gr):.2e} max {max(gr):.2e}")
    worst = min(worst, min(gr))
check("Gauss and (RT) hold on every background", max(errs) < 1e-6)
if not MUT:
    print("    slow-pair formula against the full symbol at H l = 0.01, b_0i = 0: median difference %.1e, largest %.1e" % (np.median(np.abs(dev)), np.abs(dev).max()))
    d2 = []
    for _ in range(40):
        b, N, tau, vec, err = background(quartic(), .002, 1, 1 - sh, sh, K, 0., .3); n = unit()
        d2.append(np.abs(roots(b, N, tau, K, n).imag).max() / pair_rate(*pair(b, N, tau, vec, K, n)) - 1)
    print("    the same at H l = 0.002: largest %.1e" % np.abs(d2).max())
    check("the formula is the small-l limit of the full symbol", np.abs(d2).max() < .02)
print("  scaling with l:"); 
for l in (.03, .01, .003):
    b, N, tau, vec, err = background(ISO * 6, l, sg, 1 - sh, sh, K, 0.); print(f"    H l = {l}: rate/(k l H) = {np.abs(roots(b,N,tau,K,unit()).imag).max()/l:.4f}")
print(f"  second derivation (published slow equations, by hand): Gamma^4 - (eps+2 beta)k^2 Gamma^2 + (beta^2 - eps beta)k^4 = 0, the same pair")
for kl in (10, 100, 1000): print(f"  k l = {kl}: {RATE*kl:.0f} e-folds each time the universe grows by e; ordinary dust 1")
E2 = "STABLE" if bad == n_all else "FAILS AT test 2"
print(f"  stable backgrounds: {bad} of {n_all}. WORD E2: {E2}")

print("== test 2, E3: several bulk times")
phi = (1 + 5 ** .5) / 2; ico = np.array([[0, 1, phi], [0, 1, -phi], [1, phi, 0], [1, -phi, 0], [phi, 0, 1], [-phi, 0, 1]]); ico /= np.linalg.norm(ico, axis=1)[:, None]
SI = np.einsum('ai,aj,ak,al->ijkl', ico, ico, ico, ico) * 3
for s in (.10, .16, .18, SHARE):
    b, N, tau, vec, err = background(SI, .01, -1, 1 - s, s, K, 0.); G = max(np.abs(roots(b, N, tau, K, unit()).imag).max() for _ in range(12))
    print(f"  six time-like normals, best (icosahedral) crumple, share {s:.3f}: growth/k = {G:.2e}")
print(f"  six time-like normals: theorem, total >= 6 x embedding, share at most {1/6:.4f}; needed {SHARE:.4f}: FAILS")
# fewer time-like normals: a crumple found by a climb over the 15 numbers of a symmetric quartic (scratch search, DEPARTURES D3)
KEY = [(0,0,0,0),(0,0,1,1),(0,0,2,2),(0,0,0,1),(0,0,0,2),(0,0,1,2),(1,1,1,1),(1,1,2,2),(0,1,1,1),(0,1,1,2),(1,1,1,2),(2,2,2,2),(0,1,2,2),(0,2,2,2),(1,2,2,2)]
CO = [-0.0701,-0.0715,0.1047,0.0089,-0.1363,-0.5489,0.2303,-0.319,-0.2145,-0.1885,0.2783,0.2284,0.2504,0.3841,0.2877]
SP = np.zeros((3,) * 4)
for i in np.ndindex(3, 3, 3, 3): SP[i] = CO[KEY.index(tuple(sorted(i)))]
print("  three time-like and three space-like normals (bulk 6 space + 4 time), one chosen crumple, share", round(SHARE, 3))
frac = {}
for v0 in ((0.,) if MUT == 'times' else (0., .03, .1, .3, 1., 3., 10.)):
    st = 0; mx = 0; sl = 0
    for t in range(12):
        b, N, tau, vec, err = background(SP, .003, 1, 1 - SHARE, SHARE, K, v0, .3)
        im = 0
        for _ in range(10):
            z = roots(b, N, tau, K, unit()); im = max(im, np.abs(z.imag).max()); sl = max(sl, np.sort(abs(z))[7])
        st += im < 2e-2 * sl; mx = max(mx, im)
    frac[v0] = st / 12
    print(f"    b_0i of size {v0} H: stable in all 10 directions {st}/12; largest growth/k {mx:.1e}; fastest slow wave {sl:.1e} c")
nat = np.linalg.norm(b[:, 0, 0]) * np.linalg.norm(b[:, 1:, 1:]) / 3
print(f"    size b_0i grows to in one Hubble time, |b_00||b_ij|/3 (order of magnitude): {nat:.1f} H;  pressure/energy {tau[1,1]/tau[0,0]:.1e}")
E3 = "POCKET" if frac[0.] == 1 else "FAILS AT test 2"
print("  WORD E3:", "NOT EVALUABLE: stable at an instant for chosen crumples; whether it can stay so everywhere and in time is not computed" if E3 == "POCKET" else E3)
word = "FAILS AT test 2 (motion: growth without limit at short wavelengths)" if E2.startswith("FAILS") else "CHANGED, E2 is " + E2
print("WORD canonical (a0 9.3603e-11):", word); print("WORD alt (a0 1.1312e-10):", word, "(no a0 enters)")
print("  scope: one bulk time (E1, E2). E3, several bulk times:", E3)
sys.exit(0 if all(ok) and word.startswith("FAILS") else 1)

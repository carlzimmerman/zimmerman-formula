"""TCL4 blind: known answers. nice python3 -B known.py -> known.out"""
from lib import *
from scipy.optimize import brentq
OUT = open(os.path.join(ME, 'known.out'), 'w')
def say(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
for sd in (501, 502):
    psi, I = field(sd); e = np.abs(I['after'] / I['want'] - 1).max(); say(f"(1) seed {sd}: mean excess in the balls of M0 and M0/8: drawn {np.round(I['before'], 3)}, wanted {np.round(I['want'], 6)}, made {np.round(I['after'], 6)}, off by {e:.1e}: {'PASS' if e < 1e-6 else 'FAIL'}; counted on places {np.round(I['counted'], 3)}; sigma {np.round(I['sigma'], 3)}, chi2 of the bend {I['chi2']:.1f}, rms of the field {I['rms']:.2f}")
    div = sum(np.gradient(psi[..., i], S1, axis=i) for i in range(3)); g = (np.arange(NG) - NG / 2 + .5) * S1; r = np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2)
    say(f"    minus the divergence of the displacement in the ball of M0 (plain differences): {-div[r < I['R'][0]].mean() * nb.grow(nb.ZOBS) / nb.grow(0):.3f}")
x, v, m, nc, t, I = start(501); say(f"(1b) coarse start: {len(x)} points, mass {I['mass']:.4f} M0 (wanted 6), cold share {m[:nc].sum() / m.sum():.5f} (wanted {FC:.5f})")
f = np.zeros((64,) * 3, bool); f[26:38, 26:38, 26:38] = True; X, V, M, n2, t, I = start(501, f); say(f"     a fine part changes total mass by {M.sum() / m.sum() - 1:.1e} and the momentum by {np.abs((M[:, None] * V).sum(0) - (m[:, None] * v).sum(0)).max() / np.abs(m[:, None] * v).sum():.1e} of the sum of all")
rng = np.random.default_rng(3); n = 4000000; ok = True
for Rb in (2000., 1500.):
    u = np.interp(rng.random(n), FU, UU) * Rb / 2000; c = rng.uniform(-1, 1, n); s = np.sqrt(1 - c * c); p = rng.uniform(0, 2 * np.pi, n); y = u[:, None] * np.c_[s * np.cos(p), s * np.sin(p), c]
    for d in (0., 50., 100., 300.):
        k = (((y - np.array([d, 0, 0])) ** 2).sum(1) < 1e4).mean(); q = bodymass(100., d, Rb, 1.)[0]; ok &= abs(q / k - 1) < .01; say(f'(2) body mass within 100 kpc of a place {d:.0f} kpc off, R_b {Rb:.0f}: formula {q:.6f}, sampled {k:.6f} (+- {np.sqrt(k / n):.6f}), {100 * (q / k - 1):+.2f} per cent')
say(f"(2) {'PASS' if ok else 'FAIL'} (line 1 per cent)")
y = np.r_[rng.normal(size=(3000, 3)) * 60 + [200, 0, 0], rng.normal(size=(6000, 3)) * 200]; w = np.r_[np.full(8500, .01), np.full(500, .08)]; c, b = densest(y, w, np.zeros(3)); g = np.stack(np.meshgrid(*[np.arange(-40, 41, 5.)] * 3, indexing='ij'), -1).reshape(-1, 3) + c
say(f'(3) densest place: found {np.round(c)} with {b:.2f}, planted clump at [200 0 0]; best of a fine net round it {max(w[((y - q) ** 2).sum(1) < 1e4].sum() for q in g):.2f}')
mc = RHO * S1 ** 3 * FC
for foot, tau in (('canonical', 0.), ('canonical', 2.), ('alt', 2.)):     # law halo at rest, softening 10 kpc and my point mass: the settings that differ from TCL3B
    a0 = A0[foot]; D0 = .08 / 1.08; g = np.geomspace(3, 2500, 5000); b = G * MT * nb.fbody(np.minimum(g, 2000)) / (a0 * g * g)
    K = np.array([brentq(lambda E: max(D0, E / (1 + E)) + .003 * E - (E - y), 1e-6, 1e5) - y for y in b]); Mc = K * a0 * g * g / G; N = int(Mc[-1] / mc); r = np.interp((np.arange(N) + .5) * mc, Mc, g)
    U = (np.random.default_rng(11).random(2) + np.outer(np.arange(N), [.7548776662, .5698402910])) % 1; c = 2 * U[:, 0] - 1; ph = 2 * np.pi * U[:, 1]; s = np.sqrt(1 - c * c); x = r[:, None] * np.c_[s * np.cos(ph), s * np.sin(ph), c]; T0 = time.time()
    S = nb.Run(x, 0 * x, np.full(N, mc), N, a0, tau, 0., cosmo=False, D0=D0, body=dict(x=np.zeros(3), v=np.zeros(3), m=MT), eps=10.); base = S.read()[0]; H_ = []; j = 1
    while S.t < 3 - 1e-9:
        S.step(.05 * j)
        if S.t >= .05 * j - 1e-9: H_.append(S.read()[0] / base); j += 1
    H_ = np.array(H_); L = H_[40:].mean(0); d = np.abs(H_[:, [1, 4]] - 1).max(0)
    say(f"(4) law halo at rest, softening 10, {foot} tau {tau or 'none'}: {N} points ({int(round(base[1] / mc))} in 100 kpc), {S.n} steps, {time.time() - T0:.0f} s; K over asked, mean of the last Gyr at {RAD.astype(int)}: {np.round(L, 3)}; largest single departure at 100 and 300 kpc {np.round(100 * d, 1)} per cent: {'PASS' if d.max() < .08 else 'PASS on the mean only' if np.abs(L[[1, 4]] - 1).max() < .08 else 'FAIL'}")
say('TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled')
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled

"""TCL3 blind: known answers. nice python3 -B known.py -> known.out"""
from nb import *
from scipy.optimize import brentq
OUT = open(os.path.join(HERE, 'known.out'), 'w')
def say(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
D = np.concatenate([np.linspace(.001, 3, 3000)])
w = max(np.abs(np.where(E > 0, np.maximum(d0, E / (1 + E)) + .003 * E, D) - D).max() for d0 in (.02, .074, .5, 2.) for E in [push(D, d0)]); say(f'(rule) misfit of the push rule {w:.1e}')
rng = np.random.default_rng(5); x = rng.normal(size=(3000, 3)) * 300; m = rng.uniform(1, 2, 3000); v = rng.normal(size=(3000, 3)); a, b, s = pull(x, m, v, 2000, 20., True)
d = x[None] - x[:, None]; r2 = (d ** 2).sum(-1); k = m[None] * (r2 + 400) ** -1.5; A = (k[:, :2000, None] * d[:, :2000]).sum(1); w = np.clip(1 - r2[:2000, :2000] / 22500, 0, None) ** 2 * m[:2000]; V = w @ v[:2000]
say(f'(sum) chip against plain sum: pull {np.abs(a - A).max() / np.abs(A).max():.1e}, mean velocity {np.abs(s[:2000, :3] - V).max() / np.abs(V).max():.1e}')
# (c) uniform ball, cosmic background, no push
z0 = 30.; t0 = age(z0); M = 500.; dl = .069; TH = np.linspace(1e-3, np.pi, 400001); DL = .6 * (.75 * (TH - np.sin(TH))) ** (2 / 3); th = np.interp(dl, DL, TH); B = t0 / (th - np.sin(th)); A_ = np.cbrt(G * M * B * B)
R, u = A_ * (1 - np.cos(th)), A_ / B * np.sin(th) / (1 - np.cos(th)); n = 32; g = (np.arange(-n, n + 1)) / n; q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3); q = q[(q ** 2).sum(1) < 1]
x = q * R; v = x / R * u; m = np.full(len(x), M * 3 / (4 * np.pi * n ** 3));   # mass of a place times the count: M / count had the density 0.15 per cent too high against an excess of 4 per cent, and read -1.36 per cent
S = Run(x, v, m, len(x), None, 0., t0); i = np.where((q ** 2).sum(1) > .3)[0]; tr, rr = [t0], [np.sqrt((x[i] ** 2).sum(1)).mean()]
lam = OL * H0 ** 2; k0 = len(x) ** (1 / 3); en = .5 * u * u - G * M / R - .5 * lam * R * R; pot = lambda r: 2 * (en + G * M / r + .5 * lam * r * r); rt = brentq(pot, R, 25 * R)
tb = t0 + quad(lambda y: 2 * y * (rt - R) / np.sqrt(max(pot(rt - (rt - R) * y * y), 1e-30)), 0, 1, limit=400)[0]
while S.t < tb * 1.15: S.step(tb * 1.2); tr.append(S.t); rr.append(np.sqrt((S.x[i] ** 2).sum(1)).mean())
tr, rr = np.array(tr), np.array(rr); j = rr.argmax(); p = np.polyfit(tr[j - 8:j + 9] - tr[j], rr[j - 8:j + 9], 2); tt = tr[j] - p[1] / (2 * p[0]); say(f'(c) uniform ball of {len(x)} points turns at {tt:.4f} Gyr, book {tb:.4f}: {100 * (tt / tb - 1):+.2f} per cent: {"PASS" if abs(tt / tb - 1) < .01 else "FAIL"}')
# (a) law halo at rest round the X-COP body, still space
mc = RC * Om * (81000 / 112) ** 3 * FC
for foot, a0 in A0.items():
    D0 = .08 / 1.08; g = np.geomspace(3, 3500, 5000); b = G * MT * fbody(np.minimum(g, 2000)) / (a0 * g * g)
    K = np.array([brentq(lambda E: max(D0, E / (1 + E)) + .003 * E - (E - y), 1e-6, 1e5) - y for y in b]); Mc = K * a0 * g * g / G
    N = int(Mc[-1] / mc); u = (np.arange(N) + .5) * mc; r = np.interp(u, Mc, g); 
    for tau in (0., 2.):
        rng = np.random.default_rng(7); al = np.array([.7548776662, .5698402910]); U = (rng.random(2) + np.outer(np.arange(N), al)) % 1; c = 2 * U[:, 0] - 1; ph = 2 * np.pi * U[:, 1]; s = np.sqrt(1 - c * c); x = r[:, None] * np.c_[s * np.cos(ph), s * np.sin(ph), c]
        T0 = time.time(); S = Run(x, 0 * x, np.full(N, mc), N, a0, tau, 0., cosmo=False, D0=D0, body=dict(x=np.zeros(3), v=np.zeros(3), m=MT)); base = S.read()[0]; H_ = []; nx = .05
        while S.t < 3 - 1e-9:
            S.step(3.)
            if S.t >= nx - 1e-9: H_.append(S.read()[0] / base); nx += .05
        H_ = np.array(H_); d = H_[:, [1, 4]]; last = H_[40:].mean(0); w = H_[20:][:, [1, 4]].mean(0)
        say(f'(a) {foot} tau {tau or "none"}: {N} points ({int(round(base[1] / mc))} in 100 kpc), {S.n} steps, {time.time() - T0:.0f} s. K over asked, mean of last Gyr at {RAD.astype(int)}: {np.round(last, 3)}; largest single departure at 100, 300 kpc {100 * np.abs(d - 1).max(0).round(3)} per cent, mean departure of the last 1 Gyr {np.round(100 * (last[[1, 4]] - 1), 1)}: {"PASS" if np.abs(d - 1).max() < .08 else "PASS on the mean only" if np.abs(last[[1, 4]] - 1).max() < .08 else "FAIL"}')

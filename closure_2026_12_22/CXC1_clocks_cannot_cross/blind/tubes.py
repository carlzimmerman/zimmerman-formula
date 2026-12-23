"""CXC1 blind, check (f): two tubes with known answers.
1 = clock n = 1, heat thrown away, P = K rho^2: the same equations as water behind a broken dam (exact). 2 = gas 5/3, Sod."""
from sph import *; from scipy.optimize import brentq
out = open("shock_tubes.txt", "w")
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
def lat(lo, hi, a):
    k = [np.arange(lo[i], hi[i], a) for i in range(3)]; b = np.stack(np.meshgrid(*k, indexing="ij"), -1).reshape(-1, 3)
    p = np.concatenate([b + a * np.array(o) for o in ([0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5])]); return p[(p < np.array(hi)).all(1)]
def exact(gam, KL, KR, rL, rR, heat, xi):
    PL, PR = KL * rL ** gam, KR * rR ** gam; cL = math.sqrt(gam * PL / rL)
    if heat:                                        # ideal gas shock
        dR = lambda P: rR * (P / PR + (gam - 1) / (gam + 1)) / ((gam - 1) / (gam + 1) * P / PR + 1)
        du = lambda P: math.sqrt((P - PR) * (1 / rR - 1 / dR(P)))
    else:                                           # mass and momentum only
        dR = lambda P: (P / KR) ** (1 / gam); du = lambda P: math.sqrt((P - PR) * (1 / rR - 1 / dR(P)))
    rl = lambda P: (P / KL) ** (1 / gam); ul = lambda P: 2 / (gam - 1) * (cL - math.sqrt(gam * P / rl(P)))
    P = brentq(lambda q: ul(q) - du(q), PR * 1.0001, PL); u = ul(P); r2, r3 = dR(P), rl(P); S = u * r2 / (r2 - rR); c3 = math.sqrt(gam * P / r3)
    fan = (cL * 2 / (gam + 1) - (gam - 1) / (gam + 1) * xi); ufan = 2 / (gam + 1) * (cL + xi)
    r = np.where(xi < -cL, rL, np.where(xi < u - c3, rL * (np.clip(fan, 0, None) / cL) ** (2 / (gam - 1)), np.where(xi < u, r3, np.where(xi < S, r2, rR))))
    v = np.where(xi < -cL, 0, np.where(xi < u - c3, ufan, np.where(xi < S, u, 0))); return r, v, dict(P=P, u=u, shock=S, rho_shocked=r2)
def tube(name, gam, KL, KR, rL, rR, heat, tend):
    a = .02; w = .36; q = (rL / rR) ** (1 / 3)
    pl = lat((-.6, -w, -w), (0, w, w), a); pr = lat((0, -w, -w), (.6, w, w), a * q)
    x = np.concatenate([pl, pr]); m = np.concatenate([np.full(len(pl), rL * a ** 3 / 4), np.full(len(pr), rR * (a * q) ** 3 / 4)]); L = len(pl)
    x, m = [torch.tensor(z, dtype=F, device=DEV) for z in (x, m)]; K = torch.full_like(m, KR); K[:L] = KL
    f = Fluid(x, m, K, gam, heat); f.seedH(torch.where(x[:, 0] < 0, rL, rR).to(F)); v = 0 * x
    acc = f.forces(x, v, True); t = 0.; st = 0; dt = float(f.dt)
    while t < tend - 1e-9:
        dt = min(dt, tend - t); v = v + acc * dt / 2; f.K = f.K + f.dK * dt / 2; x = x + v * dt; acc = f.forces(x, v + acc * dt / 2, st % 3 == 0)
        v = v + acc * dt / 2; f.K = f.K + f.dK * dt / 2; t += dt; st += 1; dt = float(f.dt)
    k = (x[:, 1:].abs() < .1).all(1).cpu().numpy(); X = x[:, 0].cpu().numpy()[k]; R = f.rho.cpu().numpy()[k]; V = v[:, 0].cpu().numpy()[k]
    say(f"## {name}: {len(m)} particles, {st} steps, t = {tend}, H/2 = {float(f.H.median())/2:.4f}, momentum {[round(float((m*v[:,i]).sum()),7) for i in range(3)]}")
    e0 = exact(gam, KL, KR, rL, rR, heat, np.array([0.]))[2]; say("exact:", {a_: round(b_, 4) for a_, b_ in e0.items()})
    say(" x      rho    exact    v     exact"); er = ev = nn = 0
    for c in np.arange(-.28, .33, .04):
        j = abs(X - c) < .02
        if j.sum() < 3: continue
        g = exact(gam, KL, KR, rL, rR, heat, np.linspace(c - .02, c + .02, 41) / tend); say(f"{c:6.2f} {R[j].mean():7.4f} {g[0].mean():7.4f} {V[j].mean():7.4f} {g[1].mean():7.4f}")
        er += abs(R[j].mean() - g[0].mean()) / g[0].mean(); ev += abs(V[j].mean() - g[1].mean()); nn += 1
    say(f"mean error: density {er/nn*100:.1f} per cent, speed {ev/nn:.4f} (post-shock speed {e0['u']:.3f})")
tube("clock n = 1, no heat kept", 2.0, .5, .5, 1., .125, False, .16)
tube("gas 5/3, Sod", 5 / 3, 1., .1 / .125 ** (5 / 3), 1., .125, True, .13)

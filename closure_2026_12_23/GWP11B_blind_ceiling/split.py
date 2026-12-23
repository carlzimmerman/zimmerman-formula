"""GWP11B known answer (b): the program's split against a separate minimiser of U + y_c x (free charge), 20 random bodies. Used by known.py; alone: python3 -B split.py"""
from model import *
from scipy.linalg import solveh_banded
dp = C.c_double
def prog(r, m, a0, bg, D0, yc):
    f, y, mu = np.zeros(len(r)), np.zeros(len(r)), dp(0); lib.split_test(len(r), dp(G), dp(a0), dp(bg), dp(D0), dp(.003), dp(yc), ptr(r), ptr(m), ptr(f), ptr(y), C.byref(mu)); return f, y
def EU(D, D0, e=.003):
    """E, dE/dD and U = integral of E dD, of max(D0, E/(1+E)) + e E = D; own formulas"""
    a = np.maximum((D - D0) / e, 0); E0 = D0 / (1 - D0); lo = a <= E0; b = e + 1 - D; q = np.sqrt(b * b + 4 * e * D); B = np.where(b > 0, 2 * D / np.where(b > 0, b + q, 1), (q - b) / (2 * e)); B = np.where(lo, a, B)
    cost = np.where(lo, D0 * B, D0 * E0 + (B - E0) - np.log1p(np.maximum(B, 0)) + np.log1p(E0)) + e * B * B / 2
    return B, np.where(D <= D0, 0, np.where(lo, 1 / e, 1 / (1 / (1 + B) ** 2 + e))), np.where(D <= D0, 0, B * D - cost)
def mini(r, m, a0, bg, D0, yc, S=160):
    """barrier method over the enclosed calm charge c_j at each shell; gap j runs from shell j to the next; past the last shell to 60 r_max"""
    n = len(r); re = np.append(r, r[-1]); w = (np.arange(S) + .5) / S; R = r[:, None] + (re[1:] - r)[:, None] * w; W = np.repeat((re[1:] - r)[:, None] / S, S, 1)
    t = r[-1] * np.geomspace(1, 60, 200001); Rt, Wt = np.sqrt(t[1:] * t[:-1]), np.diff(t)
    def u(c):
        E, dE, U = EU((G * c[:, None] - bg * R ** 3) / (a0 * R * R), D0); k = a0 * a0 / G
        v, d1, d2 = (k * U * R * R * W).sum(1), (a0 * E * W).sum(1), (G * dE / R ** 2 * W).sum(1); E, dE, U = EU((G * c[-1] - bg * Rt ** 3) / (a0 * Rt * Rt), D0)
        v[-1] += (k * U * Rt * Rt * Wt).sum(); d1[-1] += (a0 * E * Wt).sum(); d2[-1] += (G * dE / Rt ** 2 * Wt).sum(); return v, d1, d2
    Mt = m.sum(); d = .5 * m; e = m - d; mu = yc * Mt / n                   # d calm, e free part of each shell, both kept to full relative precision
    while True:
        for it in range(400):
            v, g, H2 = u(np.cumsum(d)); a = -mu / d + mu / e; q = mu / d ** 2 + mu / e ** 2
            # Newton step in the shares themselves: Hessian = L^T diag(H2) L + diag(q); solved for s = cumsum(step) as a tridiagonal system
            Y = np.cumsum(g[::-1])[::-1]; gd = Y - yc + a; w_ = 1 / q
            # step = -(w)(gd + L^T diag(H2) s), s = cumsum(step). Let p = L^T diag(H2) s: p_j - p_{j+1} = H2_j s_j ; s_j - s_{j-1} = -w_j (gd_j + p_j)
            ok = H2 > 1e-300; h = np.maximum(H2, 1e-14 * H2.max())
            # eliminate p: p_j = -(s_j - s_{j-1}) q_j - gd_j  ->  tridiagonal in s
            di = h + q; di[:-1] += q[1:]; rhs = -gd.copy(); rhs[:-1] += gd[1:]; D = 1 / np.sqrt(di)
            s = D * solveh_banded(np.vstack([np.append(0, -q[1:] * D[1:] * D[:-1]), np.ones(n)]), rhs * D); ps = np.cumsum((h * s)[::-1])[::-1]; ds = -w_ * (gd + ps); dec = -(gd @ ds)
            if not dec > 1e-9 * mu * n: break
            al = min(1, .99 * np.min(np.where(ds < 0, -d / np.where(ds < 0, ds, -1), np.inf)), .99 * np.min(np.where(ds > 0, e / np.where(ds > 0, ds, 1), np.inf))); slope = lambda al: ds @ (np.cumsum(u(np.cumsum(d + al * ds))[1][::-1])[::-1] - yc - mu / (d + al * ds) + mu / (e - al * ds))
            while slope(al) > .5 * dec and al > 1e-12: al *= .5          # convex: step back while far past the lowest point
            if al <= 1e-12: break
            d = d + al * ds; e = e - al * ds
        if abs(dec) < 1e-5 * mu * n: good = d.copy()              # solved at this barrier height; roundoff stops the search near 1e-8
        elif mu * n < 1e-4 * yc * Mt: d = good; break
        if mu * n < 1e-9 * yc * Mt: break
        mu *= .15
    c = np.cumsum(d); return c, np.cumsum(u(c)[1][::-1])[::-1]
def bodies(say):
    rng = np.random.default_rng(11); worst = [0, 0]; act = 0
    b = -1
    while b < 19:
        b += 1
        a0 = A0[('canonical', 'alt')[b % 2]]; n = 6000; z = rng.uniform(0, 1.5) * (b % 4 > 0); V = np.exp(rng.uniform(np.log(80), np.log(1500))) * VK; rs = np.exp(rng.uniform(np.log(5), np.log(300))); g1, g2 = rng.uniform(.5, 1.5), rng.uniform(2.2, 3.2)
        rm = 10 * V * V / a0; r = np.geomspace(rs / 100, rm, 4001); rho = (r / rs) ** -g1 * (1 + r / rs) ** (g1 - g2) * np.exp(rng.uniform(.2, 1) * np.sin(rng.uniform(1, 3) * np.log(r) + rng.uniform(0, 6))); M = np.cumsum(rho * r ** 3); M *= V * V * r[-1] / 10 / G / M[-1] * rng.uniform(1, 8)
        q = np.sort(rng.uniform(0, 1, n)); r1 = np.interp(q * M[-1], M, r); r1 = np.maximum.accumulate(r1) + np.arange(n) * 1e-9; m = M[-1] / n * rng.uniform(.5, 1.5, n); hz = H(z) / H0; bg = 4 * np.pi / 3 * G * RC * Ob * 5.41 * (1 + z) ** 3 * (b % 5 > 0); D0 = .08 / 1.08 * hz
        y0 = prog(r1, m, a0, bg, D0, 1e30)[1][0]; 
        if y0 < (30 * VK) ** 2: b -= 1; continue          # no push to speak of: draw again
        yc = rng.uniform(.1, 1.1) * y0; f, y = prog(r1, m, a0, bg, D0, yc); c, Y = mini(r1, m, a0, bg, D0, yc); gy = np.abs(y - Y).max() / yc; gf = abs((f * m).sum() - c[-1]) / m.sum(); act += yc < y0; worst = [max(worst[0], gy), max(worst[1], gf)]
        say(f'   body {b}: r {r1[0]:.1f} to {r1[-1]:.0f} kpc, z {z:.2f}, y_c {yc / VK ** 2:.3g} (km/s)^2 = {yc / y0:.2f} of the depth without ceiling: calm share {(f * m).sum() / m.sum():.5f} for {c[-1] / m.sum():.5f}; largest gap in potential {gy:.1e} y_c')
    return worst, act
if __name__ == '__main__': print(bodies(lambda x: print(x, flush=True)))

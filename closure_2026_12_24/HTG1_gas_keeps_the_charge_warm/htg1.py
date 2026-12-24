"""HTG1: can moving gas keep the calm charge warm enough to slow gas-rich discs? python3 -B htg1.py check | count
Rules: FROZEN_CRITERIA.md. Units kpc, km/s, Msun. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; import numpy as np
from scipy.integrate import solve_bvp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
G = 4.30091e-6; A0 = dict(canonical=2888.3, alt=3490.5); D0 = .0741; TU = 3.0857e16; MYR = 3.15576e13 / TU; PW = 1.989e43 / TU  # one power unit in erg/s
RHO = 1.989e33 / 3.0857e21 ** 3; B0 = 500. * 2e7 * RHO * TU; Q = .15; END = "HTG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MID = json.load(open(os.path.join(ROOT, "closure_2026_12_22/GSH1_gas_share_of_equal_discs/gsh1_width.json")))["mid"]
trap = lambda y, x: float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)))
def tail(y, x):
    """integral of y from x to the end"""
    c = np.concatenate([[0], np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(x))]); return c[-1] - c
def share(M, x): t = 10 ** (np.polyval(MID, np.clip(np.log10(M), 8.5, 11.5)) + x); return t / (1 + t)
def rhi(M, f): return .5 * 10 ** (.506 * np.log10(f * M / 1.33) - 3.293)  # Wang et al. 2016: hydrogen size against hydrogen mass
class Disc:
    def __init__(s, M, foot, far=1.2):
        s.M, s.a0 = M, A0[foot]; s.f = share(M, 0); s.R = far * rhi(M, s.f); hs, hg = 3. * ((1 - s.f) * M / 1e10) ** .3, rhi(M, s.f) / 3
        s.r = r = np.geomspace(.5, 400, 40001); e = lambda h: 1 - (1 + r / h) * np.exp(-r / h); s.gas = s.f * M * e(hg); s.gN = G * ((1 - s.f) * M * e(hs) + s.gas) / r ** 2
        s.g0 = s.gN / 2 + np.sqrt(s.gN ** 2 / 4 + s.a0 * s.gN); s.edge = r[np.argmax(s.g0 - s.gN < D0 * s.a0)]; k = r <= s.edge
        for n in ("r", "gas", "gN", "g0"): setattr(s, n, getattr(s, n)[k])
        s.v = np.sqrt(s.g0 * s.r); s.rho0 = s.dens(s.g0)
    def dens(s, g): return np.gradient(s.r ** 2 * (g - s.gN) / G, s.r) / (4 * np.pi * s.r ** 2)
    def push(s, g): D = (g - s.gN) / s.a0; return s.a0 * D / (1 - D)
    def bell(s, w=.15): return np.exp(-np.log10(s.r / s.R) ** 2 / 2 / w ** 2)
    def whole(s): t = np.clip(np.log(s.r / (s.R / 2)) / np.log(2), 0, 1); return t * t * (3 - 2 * t)
    def warm(s, shape, dex=.12):
        g = s.g0 * 10 ** (-dex * shape); rho = s.dens(g); P = tail(rho * (g - s.push(g)), s.r); return g, rho, P
    def need(s, shape, KQ=75., lo=0.):
        g, rho, P = s.warm(shape); B = B0 * KQ / 75.; k = s.r >= lo; return PW * Q * (2 - Q) * .75 * B * trap((4 * np.pi * s.r ** 2 * rho * P)[k], s.r[k])
    at = lambda s, y, r=None: float(np.interp(r or s.R, s.r, y))
def sources(M, dgas, v, R):
    """power in erg/s of the gas that one unit of x adds: supernovae, turbulence, infall; and stars per year"""
    sfr = dgas / 5e9; return dict(sn=sfr * 1e49 / 3.15576e7, turb=1.5 * dgas * 100 / (50 * MYR) * PW, fall=2 * sfr * 1e6 * v ** 2 * np.log(300 / R) / MYR * PW), sfr
def kicks(r, rho, v, sfr, dM=1e8, tb=50.):
    t = np.minimum(tb * MYR, r / v); per = .5 * (G * dM * t / r ** 2) ** 2 / (dM / sfr / 1e6 * MYR); return PW * trap(4 * np.pi * r ** 2 * rho * per, r)
def drag_fall(r, rho, vc, sfr, m=1e8): v2 = vc ** 2 * (1 + 2 * np.log(np.maximum(300 / r, 1))); return PW * 2 * sfr * 1e6 / MYR * m * 4 * np.pi * G ** 2 * 5 * trap(rho / v2, r)
def hand(s, dgas, m=1e7):
    """budget G at the disc"""
    _, sfr = sources(s.M, dgas, s.at(s.v), s.R); dm = np.gradient(s.gas / s.gas[-1], s.r) * dgas
    return dict(clumps=PW * 4 * np.pi * G ** 2 * m * 5 * trap(dm * s.rho0 / s.v, s.r), blow=kicks(s.r, s.rho0, s.v, sfr), fall=drag_fall(s.r, s.rho0, s.v, sfr))
class Far:
    """halo of GWP16's run with X = 20, growth 1; energy to lower the pull by 0.12 dex at 100 to 300 kpc"""
    def __init__(s, M, foot):
        z = np.load(os.path.join(ROOT, "_external_data/gwp16/%s_%s_20_1.npz" % (foot, "%g" % M))); o = np.argsort(z["r"]); c = np.cumsum(z["m"][o]); s.r = np.geomspace(20, 700, 4001); s.M = M + np.interp(s.r, z["r"][o], c); s.b = M
        s.top = z["r"].max(); q = np.polyfit(np.log(s.r), np.log(s.M - M), 5); s.rho = (s.M - M) * np.polyval(np.polyder(q), np.log(s.r)) / (4 * np.pi * s.r ** 3); s.v = np.sqrt(G * s.M / s.r)
        t = lambda a, b: np.clip(np.log(s.r / a) / np.log(b / a), 0, 1); s.s = t(50, 100) * (1 - t(300, 600)); s.M1 = s.M * 10 ** (-.12 * s.s)
    def need(s): return G / 4 * trap((s.M ** 2 - s.M1 ** 2) / s.r ** 2, s.r) * PW / (1e4 * MYR)
def forward(s, shape):
    """hand sigma(r) alone to the balance and solve for the charge; start from the law, not from the answer"""
    g, rho, P = s.warm(shape); k = slice(int(np.searchsorted(s.r, 2.)), int(np.searchsorted(s.r, .9 * s.edge)), 40); r, S2 = s.r[k], (P / rho)[k]; Mc = s.r ** 2 * (g - s.gN) / G; M0 = s.r ** 2 * (s.g0 - s.gN) / G; U = 1e10
    f = lambda x, r: np.interp(x, s.r, r)
    def F(x, y): gN = f(x, s.gN); gc = G * y[0] * U / x ** 2; D = np.clip(gc / s.a0, 1e-6, .999); p = y[1]; S = np.interp(x, r, S2); return np.array([4 * np.pi * x ** 2 * p / S * 1e6 / U, -p / S * (gN + gc - s.a0 * D / (1 - D))])
    a, b = f(r[0], Mc) / U, f(r[-1], Mc) / U; y0 = np.array([f(r, M0) / U, f(r, s.rho0) * S2 / 1e6]); sol = solve_bvp(F, lambda p, q: np.array([p[0] - a, q[0] - b]), r, y0, tol=1e-6, max_nodes=60000); m = sol.sol(r)[0] * U
    return sol.success, float(np.max(np.abs(m / f(r, Mc) - 1))), float(np.max(np.abs(f(r, M0) / f(r, Mc) - 1)))
def box(q, seed=1, N=200000, T=2., dt=.01):
    """N bits at random speeds; each meets another with the odds dt per step (time in units of one meeting); each pair loses q of its relative motion along its own line"""
    R = np.random.default_rng(seed); v = R.normal(size=(N, 3)); E = [(v ** 2).sum()]
    for _ in range(int(T / dt)):
        p = R.permutation(N)[:2 * R.binomial(N // 2, dt)].reshape(-1, 2); w = v[p[:, 0]] - v[p[:, 1]]; v[p[:, 0]] -= q * w / 2; v[p[:, 1]] += q * w / 2; E.append((v ** 2).sum())
    return -np.log(E[-1] / E[0]) / T
def check():
    want = Q * (2 - Q) / 2; got = [box(Q, s) for s in (1, 2, 3)]; nul = box(0.); ok = abs(np.mean(got) / want - 1) < .05 and abs(nul) < 1e-10
    print("made-up box: energy lost per meeting time %.4f %.4f %.4f, by hand %.4f (ratio %.3f); q = 0: %.1e -> %s" % (*got, want, np.mean(got) / want, nul, "PASS" if ok else "FAIL")); O = [ok]
    for foot in A0:
        for M in (1e9, 1e10, 1e11):
            s = Disc(M, foot); _, rho, P = s.warm(0 * s.r); z = np.max(np.abs(P) / (s.rho0 * s.v ** 2)); u = [forward(s, x) for x in (s.whole(), s.bell())]; ok = z < 1e-6 and all(x[0] and x[1] < .01 for x in u); O.append(ok)
            print("%-9s %.0e: no heating, pressure at most %.1e of rho v^2; planted warmth handed back: whole halo off by %.1e (start was off by %.2f), bell %.1e (%.2f) -> %s" % (foot, M, z, *u[0][1:], *u[1][1:], "PASS" if ok else "FAIL"))
    print("ALL PASS" if all(O) else "A CHECK FAILS"); print(END)
def count():
    res = {}
    for foot in A0:
        print("\n== %s" % foot); T = {}
        for M in (1e9, 1e10, 1e11):
            s = Disc(M, foot); dg = (share(M, .5) - share(M, -.5)) * M; a, b = s.bell(), s.whole(); S, sfr = sources(M, dg, s.at(s.v), s.R)
            print("\nordinary mass %.0e: gas share %.2f at x = 0, one unit of x moves %.2e Msun of gas, %.2f stars/yr; last ring %.1f kpc, push lets go at %.1f kpc, speed there %.0f km/s, charge density %.2e Msun/kpc^3" % (M, s.f, dg, sfr, s.R, s.edge, s.at(s.v), s.at(s.rho0)))
            for n, sh in (("bell at the last ring", a), ("whole halo", b)):
                g, rho, P = s.warm(sh); sg = np.sqrt(np.maximum(P / rho, 0)); print("  %-22s random speed in one direction at R/2, R, 1.5 R: %.0f %.0f %.0f km/s = %.2f of the disc's speed at R; lost with a time of %.0f Myr there; need %.2e erg/s" % (n, *[s.at(sg, min(k * s.R, s.edge * .98)) for k in (.5, 1, 1.5)], s.at(sg) / s.at(s.v), 1 / (Q * (2 - Q) / 2 * B0 * s.at(rho)) / MYR, s.need(sh)))
            N = s.need(a); H = hand(s, dg); g = sum(H.values()); E = sum(S.values()); print("  sources of one unit of x: supernovae %.1e, turbulence %.1e, infall %.1e erg/s" % tuple(S.values())); print("  gravity hands over: clumps %.1e, blow-outs %.1e, infalling lumps %.1e erg/s" % tuple(H.values()))
            row = dict(G=N / g, E=N / E / .03, ceilG=N / g / 10, ceilE=N / E / .1, all=N / E, far=None, need=N, whole=s.need(b)); far = Disc(M, foot, 1.8); row["ring15G"] = far.need(far.bell()) / sum(hand(far, dg).values()); row["ring15E"] = far.need(far.bell()) / E / .03
            row["KQ50"], row["KQ100"] = s.need(a, 50) / g, s.need(a, 100) / g; row["shellG"] = s.need(a, lo=s.R / 2) / g
            print("  LAST RING needed over available: G %.0f | E %.1f | ceiling G x 10 %.1f, E at 10 per cent %.1f, every erg %.2f | ring 1.5 times farther G %.0f E %.1f | K q 50, 100: %.0f %.0f | loss inside R/2 forgiven: %.0f; whole halo G %.0f E %.1f" % (row["G"], row["E"], row["ceilG"], row["ceilE"], row["all"], row["ring15G"], row["ring15E"], row["KQ50"], row["KQ100"], row["shellG"], row["whole"] / g, row["whole"] / E / .03))
            if M > 2e9:
                h = Far(M, foot); N2 = h.need(); k = (h.r >= 100) & (h.r <= 300); r, rho, v = h.r[k], h.rho[k], h.v[k]; hb, hf = kicks(r, rho, v, sfr), drag_fall(r, rho, v, sfr); g2 = hb + hf; v2 = float(np.interp(100, h.r, h.v)); E2 = S["sn"] + S["turb"] + 2 * sfr * 1e6 / MYR * v2 ** 2 * np.log(3) * PW
                row["far"] = dict(G=N2 / g2, E=N2 / E2 / .03, ceilG=N2 / g2 / 10, ceilE=N2 / E2 / .1, need=N2); print("  100 TO 300 KPC: mass inside 100, 300 kpc %.1e %.1e (run reaches %.0f kpc), speed %.0f %.0f km/s; energy %.1e erg = %.1e erg/s over 10 Gyr; gravity hands over: blow-outs %.1e, infall %.1e" % (*[np.interp(x, h.r, h.M) for x in (100, 300)], h.top, *[np.interp(x, h.r, h.v) for x in (100, 300)], N2 * 1e10 * 3.15576e7, N2, hb, hf))
                print("  needed over available: G %.0f | E %.1f | ceiling G x 10 %.0f, E at 10 per cent %.1f" % tuple(row["far"][x] for x in ("G", "E", "ceilG", "ceilE")))
            else:
                fd = .8 * M; Sd = sources(M, fd, s.at(s.v), s.R)[0]; low = [-.06 * sum(hand(s, fd).values()) / N, -.06 * .03 * sum(Sd.values()) / N, -.06 * .1 * sum(Sd.values()) / N]; row["low"] = low; print("  a small disc, four fifths gas, all its gas counted: speed at the edge lowered by G %+.4f, E %+.3f, E at 10 per cent %+.3f dex (allowed -0.026)" % tuple(low))
            T["%g" % M] = row
        big = [T["1e+10"], T["1e+11"]]; word = lambda t1, t2, low: "GAS HEATING CARRIES IT" if max(t1, t2) <= 1.5 and low > -.026 else "CARRIES A PART" if min(t1, t2) <= 5 and low > -.026 else "FAR TOO WEAK" if min(t1, t2) > 5 else "CARRIES A PART BUT BREAKS SMALL DISCS"
        L = T["1e+09"]["low"]; m = lambda k, f=None: min(x[k] if f is None else x["far"][f] for x in big); W = {"G (the rule)": word(m("G"), m("far", "G"), L[0]), "E": word(m("E"), m("far", "E"), L[1]), "ceiling G": word(m("ceilG"), m("far", "ceilG"), 10 * L[0]), "ceiling E": word(m("ceilE"), m("far", "ceilE"), L[2]), "ring 1.5": word(m("ring15G"), m("far", "G"), L[0]), "K q 50": word(m("KQ50"), m("far", "G"), 1.5 * L[0]), "K q 100": word(m("KQ100"), m("far", "G"), L[0])}
        print("\n%s: T at the last ring %.0f (E %.1f), at 100 to 300 kpc %.0f (E %.1f); carried %.2g per cent and %.2g per cent" % (foot, m("G"), m("E"), m("far", "G"), m("far", "E"), 100 / m("G"), 100 / m("far", "G"))); [print("   %-14s %s" % x) for x in W.items()]
        res[foot] = dict(rows=T, words=W, fragile=len(set(W.values())) > 1); print("   word %s%s" % (W["G (the rule)"], ", FRAGILE" if res[foot]["fragile"] else ""))
    json.dump(res, open(os.path.join(HERE, "htg1.json"), "w"), indent=1); print("\n" + END)
if __name__ == "__main__": dict(check=check, count=count)[sys.argv[1]]()

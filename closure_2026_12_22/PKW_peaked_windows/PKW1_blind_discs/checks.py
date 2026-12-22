"""PKW1 known answers for e(u) and the disc program. PKW1_MUTATE=1: e times 2/3 in the deep end; exits 1."""
import math, os, sys, time
import numpy as np
import disc as D, eofu as EU
HERE = os.path.dirname(os.path.abspath(__file__)); LOG = []; BAD = []
def say(s): print(s, flush=True); LOG.append(s)
def ok(n, c): say(f"  {'PASS' if c else 'FAIL'}  {n}"); BAD.extend([] if c else [n])
law_g = lambda gN, a0: 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
CONV = 1e6 / 3.0857e19; FOOT = dict(canonical=9.3603e-11 / CONV, alt=1.1312e-10 / CONV)
Es = {m: EU.E(m) for m in (3, 4, 0)}
if __name__ == "__main__":
    say(f"PKW1 checks{' -- MUTATE (deep constant of e times 2/3)' if EU.MUT else ''}. kappa = 1/2 FITTED; adopts nothing.")
    for m, o in Es.items(): say(f"  m = {m}: e -> {o.C:.5f} / sqrt(u) for small u; {o(np.array([1e8]))[0][0] * 1e8:.5f} / u for large u; |H/K| at the end of the contour {o.r_end:.0e}; least e sqrt(u)(1 + sqrt u) {o.g.min():.4f}")
    say("Point mass by direct sums over windows, g_N/a0 = 1e-5 to 1e3")
    a0 = FOOT["canonical"]; M = 1e10; y = 10.0 ** np.arange(-5, 3.01, 0.5); r = np.sqrt(D.G * M / (y * a0))
    def pt(x, s): f = M * (2 * math.pi * s) ** -1.5 * np.exp(-x * x / (2 * s)); return f, f * (x * x / s ** 2 - 3 / s)
    for m in Es:
        g = np.array([D.round_pull([x], pt, a0, ("m", m, Es[m]), x * np.exp(np.arange(-3.6, 7.0, 0.1)))[0] for x in r]); t = (y * a0 + g) / law_g(y * a0, a0) - 1
        ok(f"m = {m}: largest relative error {np.max(np.abs(t)):.1e} (line 1e-3)", np.max(np.abs(t)) < 1e-3)
    if EU.MUT: open(os.path.join(HERE, "checks_MUTATE.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
    say("Small round ball (0.01 kpc) seen from outside by the disc program, and exact answers for a Gaussian lump")
    res = D.Res(1); R = np.array([1., 3., 10., 30., 100.]); jobs = [(0, FOOT[f], ("m", m, Es[m])) for f in FOOT for m in Es]
    for M in (1e7, 1e9, 1e11):
        g = D.pull([D.Balls([0.01], [M / (4 / 3 * math.pi * 0.01 ** 3)])], [[1.]], jobs, R, res, 0.02, 3000.); gN = D.G * M / R ** 2
        t = np.array([(gN + g[j]) / law_g(gN, jobs[j][1]) - 1 for j in range(len(jobs))]); ok(f"ball of {M:.0e} Msun, 1 to 100 kpc, g_N/a0 {gN[-1] / a0:.0e} to {gN[0] / a0:.0e}: largest error {np.max(np.abs(t)):.1e} (1e-3)", np.max(np.abs(t)) < 1e-3)
    b = 2.0; M = 3e9; s0 = b * b; R = np.array([.3, 1., 2., 4., 8., 20.])
    def ga(x, s): v = s + s0; f = M * (2 * math.pi * v) ** -1.5 * np.exp(-x * x / (2 * v)); return f, f * (x * x / v ** 2 - 3 / v)
    lump = D.Sep(lambda x: M / (2 * math.pi * s0) * np.exp(-x * x / (2 * s0)), D.GauZ(s0), 9 * b)
    gd = D.pull([lump], [[1.]], jobs + [(0, 1., ("N",)), (0, 1., ("C",))], R, res, 0.02, 600.); S = np.exp(np.arange(math.log(0.02), math.log(1200.), 0.1))
    for m in Es: q = D.round_pull(R, ga, a0, ("m", m, Es[m]), S); j = [i for i, x in enumerate(jobs) if x[1] == a0 and x[2][1] == m][0]; ok(f"Gaussian lump inside and out, m = {m}: disc program against the round program {np.max(np.abs(gd[j] / q - 1)):.1e} (1e-3)", np.max(np.abs(gd[j] / q - 1)) < 1e-3)
    x = R / b; gN = D.G * M / R ** 2 * (np.array([math.erf(t / math.sqrt(2)) for t in x]) - math.sqrt(2 / math.pi) * x * np.exp(-x * x / 2))
    ok(f"e = w = 1 returns Newton {np.max(np.abs(gd[-2] / gN - 1)):.1e} (1e-3)", np.max(np.abs(gd[-2] / gN - 1)) < 1e-3)
    ok(f"e = 1, w = c without the cut returns Newton / 3 {np.max(np.abs(3 * gd[-1] / gN - 1)):.1e} (1e-3)", np.max(np.abs(3 * gd[-1] / gN - 1)) < 1e-3)
    j = [i for i, x in enumerate(jobs) if x[1] == a0]
    for i in j: say(f"  information: added pull inside the lump over the algebraic law's, m = {jobs[i][2][1]}, R/b = {', '.join(f'{t:g}' for t in x)}: " + ", ".join(f"{t:.3f}" for t in gd[i] / (law_g(gN, a0) - gN)))
    say(f"failed: {BAD or 'none'}"); open(os.path.join(HERE, "checks.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)

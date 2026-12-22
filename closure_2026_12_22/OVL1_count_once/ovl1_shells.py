#!/usr/bin/env python3
"""OVL1 attack D4: does the cold halo keep its shape under its own law? Spherical shells of cold matter moving in the count-once pull.   nice -n 5 python3 -W ignore -B ovl1_shells.py [threshold] [MUTATE] -> ovl1_shells[_threshold].out
Cold shells feel y: b + c where the pulls are locked (b + c >= law(b - s)), a0 (c + s)/(a0 - c - s) in the law zone (s in a0, 0 for the first equation); b from ordinary matter, c from the shells inside. Start: isotropic equilibrium (Eddington) of the counted halo with ordinary matter spread like the cold part (1/6.41 of all mass);
the ordinary matter then sinks to its exponential disc's round equivalent over 1.5 Gyr and the law's own cold pull switches on with it; then 20 crossing times (2 pi r/v at 10 kpc). A twin run with Newton's pull all through separates the law from the discreteness of the shells.
Graded (FROZEN_CRITERIA section 3, D4): cold mass inside 10 and 30 kpc after the settling, first against last of the 20 crossing times, within 15 per cent. Printed: the response M_c(r)/M_c,0(r) against part C's formula 0.45 + 0.38 (h + 1.16)^0.53, h = 5.41 (y/c - 1), c = the cold part before anything sank, as in ovl1_rows.py.
MUTATE: cold's own pull made 0.6 of what the law asks after the settling: the halo must swell and the run exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; import numpy as np
np.seterr(all="ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE); from ovl1_s import S as THR, TAG; MUT = "MUTATE" in sys.argv[1:]; OUT, BAD = [], []; t0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
G = 4.30091e-6; KMS2 = 3.0856775814913673e19 / 1e6; A0 = {"canonical": 9.3603e-11 * KMS2, "alt": 1.1312e-10 * KMS2}          # kpc, km/s, Msun; a0 in (km/s)^2/kpc; 1 kpc/(km/s) = 0.978 Gyr
J = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LR = np.array(J["lgMb"]), np.array(J["lgM200"]["a"]) - np.array(J["lgMb"]); RHOC = 3 * 0.07 ** 2 / (8 * math.pi * G); mn = lambda x: np.log1p(x) - x / (1 + x)
def halo(Mb): M = Mb * 10 ** float(np.interp(math.log10(Mb), LB, LR)); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; return M, c, (3 * M / (800 * math.pi * RHOC)) ** (1 / 3)
law = lambda b, a0: 0.5 * b + np.sqrt(0.25 * b * b + a0 * b)
def ypull(b, c, a0): k = c + THR * a0; return np.where(b + c >= law(np.maximum(b - THR * a0, 0), a0), b + c, a0 * k / np.maximum(a0 - k, 1e-3 * a0))
def eddington(r, rho, phi, n, rng):
    """n shells (r, v_r, L) of equal mass from an isotropic equilibrium; tables r, rho, phi (rising, -> 0)"""
    E = -phi; o = np.argsort(E); e, d = E[o], rho[o]; L1 = np.gradient(np.log(d), np.log(e)); d1 = d * L1 / e; d2 = np.gradient(d1, e); u = np.geomspace(1e-4, 1, 160); f = np.zeros(len(e)); w = np.gradient(u)
    for i, ei in enumerate(e): t = ei * (1 - u ** 2); f[i] = np.sum(np.interp(t, e, d2) * 2 * math.sqrt(ei) * w) + d1[0] / math.sqrt(ei)             # Int d2rho/dE'^2 dE'/sqrt(E - E')
    f = np.maximum(f, 0); m = np.concatenate([[0], np.cumsum(0.5 * (rho[1:] * r[1:] ** 2 + rho[:-1] * r[:-1] ** 2) * np.diff(r))]); m /= m[-1]; R = np.interp((np.arange(n) + 0.5) / n, m, r); psi = np.interp(R, r, E); v = np.zeros(n); x = np.linspace(0, 1, 240)[1:]
    for a in range(0, n, 2000):
        p = psi[a:a + 2000]; F = np.interp(p[:, None] * (1 - x ** 2), e, f) * x ** 2; cp = np.cumsum(F, 1); q = rng.random(len(p)) * cp[:, -1]; j = np.array([np.searchsorted(c_, q_) for c_, q_ in zip(cp, q)]); v[a:a + 2000] = np.sqrt(2 * p) * x[np.minimum(j, len(x) - 1)]
    mu = 2 * rng.random(n) - 1; return R, v * mu, R * v * np.sqrt(1 - mu ** 2)
def run(foot, Mb, Rd, newton, n=12000, seed=5):
    a0 = A0[foot]; M, c, R2 = halo(Mb); rs = R2 / c; r = np.geomspace(1e-2, 6 * R2, 1200); rho = 1 / (r / rs * (1 + r / rs) ** 2) * np.exp(-(r / (1.6 * R2)) ** 2); l = np.diff(r); me = np.concatenate([[0], np.cumsum(0.5 * (rho[1:] * r[1:] ** 2 + rho[:-1] * r[:-1] ** 2) * l)]) + rho[0] * r[0] ** 3 / 2; k = (M / np.interp(R2, r, me)); Mt = me * k
    g = G * Mt / r ** 2; phi = -(np.concatenate([np.cumsum((0.5 * (g[1:] + g[:-1]) * l)[::-1])[::-1], [0]]) + G * Mt[-1] / r[-1]); rng = np.random.default_rng(seed); R, vr, Lz = eddington(r, rho, phi, n, rng); fc = 5.41 / 6.41; mc = Mt[-1] * fc / n
    disc = lambda x: Mb * (1 - (1 + x / Rd) * np.exp(-x / Rd)); early = lambda x: np.interp(x, r, Mt) * (1 - fc)                                                                              # ordinary matter late and early (what is not in the disc stays spread out)
    v10 = math.sqrt(10 * float(np.maximum(law(G * disc(10.) / 100, a0), G * disc(10.) / 100 + G * fc * np.interp(10., r, Mt) / 100))); tc = 2 * math.pi * 10 / v10; T1, T2 = 1.5 / 0.978, 1.0 / 0.978; tend = T1 + T2 + 20 * tc; rec = []; t = 0.0
    # each shell keeps its orbital plane: leapfrog in (x, y) with the centre softened; the table of pulls is renewed at every step (a stale table makes the noise pull shells inward: +50 per cent inside 5 kpc in 10 Gyr)
    X = np.stack([R, 0 * R]); V = np.stack([vr, Lz / np.maximum(R, 1e-6)]); lg = np.linspace(math.log(0.02), math.log(8 * R2), 700); rg = np.exp(lg); l0, dl = lg[0], lg[1] - lg[0]; soft2 = 0.05 ** 2; Dg, Eg = disc(rg), early(rg); h = 3.0e-4; nst = int(round(tend / h)); h = tend / nst; next_ = T1 + T2; H2 = 0.5 * h
    def table(R, t):
        o = np.sort(R); m_ = mc * np.interp(rg, o, np.arange(1, n + 1) - 0.5, left=0.0); m_ = np.where(rg < o[0], 0.5 * mc * (rg / o[0]) ** 3, m_); s = min(max(t / T1, 0), 1); s = s * s * (3 - 2 * s); x = rg * rg + soft2; c = G * m_ / x; b = G * (s * Dg + (1 - s) * Eg) / x; a = b + c
        if not newton: a = (1 - s) * a + s * ypull(b, c, a0)
        if MUT and t > T1 + T2 and not newton: a = 0.6 * a
        return a / np.sqrt(x)                                                                                    # pull over radius, finite at the centre
    def kick(X, tab): R = np.sqrt(X[0] ** 2 + X[1] ** 2 + soft2); u = np.clip((np.log(R) - l0) / dl, 0, len(rg) - 1.001); i = u.astype(np.int64); u = u - i; return -(tab[i] * (1 - u) + tab[i + 1] * u) * X
    tab = table(np.sqrt((X ** 2).sum(0)), 0.0); A_ = kick(X, tab)
    for i in range(nst):
        V += H2 * A_; X += h * V
        tab = table(np.sqrt((X ** 2).sum(0)), t)
        A_ = kick(X, tab); V += H2 * A_; t += h
        if t >= next_: R = np.sqrt((X ** 2).sum(0)); rec.append([t] + [mc * float((R < q_).sum()) for q_ in (5, 10, 20, 30, 60)]); next_ += tc / 8
    rec = np.array(rec); av = lambda s_: rec[s_, 1:].mean(0); q = slice(0, 16), slice(-16, None); fin = av(slice(-32, None)); base = np.array([fc * np.interp(x, r, Mt) for x in (5, 10, 20, 30, 60)]); return dict(first=av(q[0]), last=av(q[1]), fin=fin, base=base, tc=tc * 0.978, steps=nst, disc=disc, M=M)
if __name__ == "__main__":
    P(f"OVL1 attack D4{' MUTATE (cold pull x 0.6 after settling)' if MUT else ''}: cold shells under the count-once law{f', threshold s = {THR:.5f} a0' if THR else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    for foot in ("canonical", "alt"):
        for Mb, Rd in ((1e10, 3.5), (6e10, 3.0)):
            A = {}
            for nw in (False, True): A[nw] = run(foot, Mb, Rd, nw)
            s, w = A[False], A[True]; d = s["last"] / s["first"] - 1; dn = w["last"] / w["first"] - 1; x = np.array([5, 10, 20, 30, 60.]); b, c = G * s["disc"](x) / x ** 2, G * s["base"] / x ** 2; h = 5.41 * (ypull(b, c, A0[foot]) / c - 1); form = 0.45 + 0.38 * (h + 1.16) ** 0.53
            P(f"[{foot}] {Mb:.0e} Msun in {s['M']:.1e}: crossing time at 10 kpc {s['tc']:.2f} Gyr, {s['steps']} steps; cold mass inside 5, 10, 20, 30, 60 kpc, last against first of the 20 crossings: " + " ".join(f"{100 * v:+.1f}" for v in d) + " per cent (Newton twin " + " ".join(f"{100 * v:+.1f}" for v in dn) + ")")
            check(f"twin {foot} {Mb:.0e}", abs(dn[1]) < 0.10 and abs(dn[3]) < 0.10, "Newton twin steady within 10 per cent: the shells themselves do not heat the halo"); P(f"   response M_c / start: " + " ".join(f"{v:.2f}" for v in s["fin"] / s["base"]) + "; formula " + " ".join(f"{v:.2f}" for v in form) + "; Newton twin " + " ".join(f"{v:.2f}" for v in w["fin"] / w["base"]) + f"   [{time.time() - t0:.0f} s]"); check(f"D4 {foot} {Mb:.0e}", abs(d[1]) < 0.15 and abs(d[3]) < 0.15, "mass inside 10 and 30 kpc steady within 15 per cent")
    P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"ovl1_shells{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

#!/usr/bin/env python3
"""PKW5 controls, lone galaxies, and where the reaction goes.   nice -n 10 python3 -W ignore -B pkw5_check.py [MUTATE] -> pkw5_check[_MUTATE].out ; exit 1 if a control fails
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from pkw5_lib import *
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P(f"PKW5 controls{' MUTATE (e times 2/3)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== 1. Controls")
for m in MS: P(f"   m = {m}: phi rises to {LAW[m].top:.4f} at u = {LAW[m].utop:.3f}, then sinks to a plateau of {LAW[m].flat:.4f}: not a rising function all the way, so the bracket can close again (DEPARTURES.md D1)")
r = np.geomspace(.5, 1000, 12)
for f in FEET:
    S = Round(r, point=1e10, mean=False, lo=.005); b = GK * 1e10 / r ** 2
    for m in MS: v = {F: np.log10((b + S.pull(F, m, f, 0)[0]) / law(b, A0[f])) for F in FORMS}; check(f"point_mass_law m {m} {f}", max(abs(x).max() for x in v.values()) < .004, f"no cold part, no mean, no cut: log pull over the law at 0.5 to 1000 kpc within {max(abs(x).max() for x in v.values()):.4f} dex in J0, J1 and J2")
# moved shells: the energy's change against the pull along the way
M = 1e10; sh = shells(m200(M), 0., 60); R1, R2 = 25., 28.; xr = np.linspace(R1, R2, 5)
def energy(F, m, f, dm=0., x=30., cold=False):
    U = 0.; dl = .09
    for rs in np.exp(np.arange(math.log(CUT[f]) + dl / 2, math.log(2000), dl)):
        n = 30; e_ = np.linspace(0, 1.8 * rs + (R2 if not cold else 0), n + 1); t, w = np.polynomial.legendre.leggauss(8); y = (e_[:-1, None] + (e_[1] - e_[0]) * (t + 1) / 2).ravel(); wy = np.tile(w * (e_[1] - e_[0]) / 2, n); b, qb = smooth(y, (np.array([0., x if not cold else 1.]), np.array([M, 0. if cold else dm])), rs); k, qk = smooth(y, (np.append(sh[0], x if cold else 1.), np.append(sh[1], dm if cold else 0.)), rs); U += -2 * math.pi * GK * 2 * rs * rs * dl * (4 * math.pi * y * y * wy * vari(F, m, f, b + RHOB0, qb, k + X5 * RHOB0, qk, rs, True)).sum()
    return U
for m in MS:
    for F in FORMS:
        o = []; S = Round(xr, point=M, cs=sh[0], cm=sh[1], lo=CUT["canonical"], hi=2000); p = S.pull(F, m, "canonical", 0)
        for cold in (False, True):
            if F == "J0" and cold: continue
            d = 300.; g = [(energy(F, m, "canonical", d, x, cold) - energy(F, m, "canonical", -d, x, cold)) / (2 * d) for x in (R1, R2)]; want = np.trapz(p[int(cold)], xr); o.append((g[1] - g[0]) / want - 1)
        check(f"energy_and_pull {F} m {m}", max(map(abs, o)) < .03, f"a shell moved from 25 to 28 kpc: work from the energy over work from the pull, less 1: ordinary {o[0]:+.4f}" + (f", cold {o[1]:+.4f}" if len(o) > 1 else ""))
# force and counterforce: galaxy (Gaussian of width 1 kpc) moved 6 kpc off the centre of a halo of three Gaussians
GAU = [(3e10, 8.), (6e10, 20.), (6e10, 45.)]; MB = 1e10; D_ = 6.
def gs(M_, v, R, z): V = v; d = R * R + z * z; k = M_ * (2 * math.pi * V) ** -1.5 * np.exp(-d / 2 / V); return k, k * (d / V - 3) / V, -z / V * k, (-z / V * (d / V - 3) + 2 * z / V) / V * k
def forces(F, m, f):
    tot = np.zeros(2); dl = .12; t, w = np.polynomial.legendre.leggauss(80)
    for rs in np.exp(np.arange(math.log(CUT[f]) + dl / 2, math.log(1500), dl)):
        ss = rs * rs; h = 1.8 * math.sqrt(ss + 1) + .5; R = h * (t + 1) / 2; wR = w * h / 2; z = h * t; wz = w * h; R_, Z_ = R[:, None], z[None]; b = gs(MB, ss + 1., R_, Z_); K = [gs(a, ss + v * v, R_, Z_ - D_) for a, v in GAU]; k = [sum(q[i] for q in K) for i in range(4)]; V = vari(F, m, f, b[0] + RHOB0, b[1], k[0] + X5 * RHOB0, k[1], rs); wt = 2 * math.pi * R_ * wR[:, None] * wz[None] * 2 * math.pi * GK * 2 * ss * dl
        tot += [(wt * (V[0] * b[2] + V[1] * b[3])).sum(), (wt * (V[2] * k[2] + V[3] * k[3])).sum()]
    return -tot / MB
NW = sum(GK * a * D_ * (math.erf(D_ / math.sqrt(2 * (v * v + 1))) / D_ ** 3 - math.sqrt(2 / math.pi) * math.exp(-D_ ** 2 / 2 / (v * v + 1)) / (D_ ** 2 * math.sqrt(v * v + 1))) for a, v in GAU)
for m in MS:
    for F in FORMS: a = forces(F, m, "canonical"); check(f"force_and_counterforce {F} m {m}", abs(a.sum()) < .005 * NW, f"extra force per galaxy mass on the galaxy {a[0] * 1e12:+.4f}, on the halo {a[1] * 1e12:+.4f}, sum {a.sum() * 1e12:+.4f}; Newton's pull {NW * 1e12:.2f} (1e-12 m/s^2; signs along the line to the halo's centre)")
if MUT: P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, "pkw5_check_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
P("\n== 2. Lone galaxies with halos as counted, today, means counted: log10(pull on light / hand rule max(law(b), b + c)); radii 3, 6, 12, 25, 50, 100, 200, 400 kpc"); r = np.array([3, 6, 12, 25, 50, 100, 200, 400.])
for f in FEET:
    for Mb in (1e9, 1e10, 6e10):
        M_ = m200(Mb); s_ = shells(M_, 0.); S = Round(r, point=Mb, cs=s_[0], cm=s_[1]); b, c = GK * Mb / r ** 2, GK * coldin(M_, r, 0.) / r ** 2; h = np.maximum(law(b, A0[f]), b + c)
        for k in CANDS: P(f"[{f}] {Mb:.0e} {NAME(k)}: {np.log10(np.maximum(b + c + S.pull(*k, f)[0], 1e-20) / h).round(3).tolist()}")
P("\n== 3. Where the reaction goes: the cold part's own pull over Newton's, less 1, at 0.03, 0.1, 0.3, 0.5, 1, 1.5, 2, 3 R200 (minus: pushed out)")
for f in FEET:
    for Mb in (1e9, 1e10, 6e10):
        M_ = m200(Mb); s_ = shells(M_, 0.); x = np.array([.03, .1, .3, .5, 1, 1.5, 2, 3]) * par(M_, 0.)[1]; S = Round(x, point=Mb, cs=s_[0], cm=s_[1]); N = GK * (Mb + coldin(M_, x, 0.)) / x ** 2
        for k in CANDS[1:3] + CANDS[4:]: P(f"[{f}] {Mb:.0e} {NAME(k)}: {(S.pull(*k, f)[1] / N).round(4).tolist()}")
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, "pkw5_check.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

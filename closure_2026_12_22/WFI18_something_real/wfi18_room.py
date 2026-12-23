"""WFI18 part A.3: with ONE pull for light and motion, how low can the light at 60 to 300 kpc go when the pull at 30 to 150 and 150 to 300 kpc is that of the simulated halo? 1. any density falling outwards (linear programme over nested uniform balls); 2. plain shapes a stiff or puffed cold field could give. No sky data. python3 -W ignore -B wfi18_room.py -> wfi18_room.out
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import sys; sys.argv = [sys.argv[0], "x", "x"]
from wfi18_lib import *; from scipy.optimize import linprog
OUT = []
def P_(s): print(s, flush=True); OUT.append(s)
q, rv, cc = relation(); RB = np.geomspace(20, 5000, 160); w = np.ones(len(RM)); w[2 * IN:] = 0; Rr = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
def ball(b):
    """uniform ball of mass 1 and radius b: signal and mass inside RT"""
    x = np.minimum(RM / b, 1); m2 = 1 - (1 - x ** 2) ** 1.5; S = 3 / (2 * np.pi * b * b) * np.sqrt(np.maximum(1 - x * x, 0)); return (m2 / np.pi / RM ** 2 - S) / 1e6, np.minimum(RT / b, 1) ** 3
B = [ball(b) for b in RB]; bs, bm = np.array([x[0] for x in B]), np.array([x[1] for x in B]); bins = ((30, 150), (150, 300)); bp = np.array([[pullmean(m, *k) for k in bins] for m in bm])
def amp(s, T): z = ring(s)[:IN]; t = ring(T)[:IN]; e = 1 / Rr[:IN]; return (z * t / e ** 2).sum() / (t * t / e ** 2).sum()        # noise of a ring falls as 1/R for rings of equal width in log R
low = []
for nm, lM, lms in zip(NAMES, (12.35, 12.75, 13.35), (10.75, 11.0, 11.3)):
    M, Ms = 10 ** lM, 10 ** lms; Rv, c = np.interp(lM, q, rv) * M ** (1 / 3), np.interp(lM, q, cc); H = nfw(M - Ms, Rv, c); st = Ms / np.pi / RM ** 2 / 1e6; T = dsig(H) + st; mt = np.array([m3(H, r) for r in RT]) + Ms; p0 = np.array([pullmean(mt, *k) for k in bins]); ps = np.array([pullmean(np.full(len(RT), Ms), *k) for k in bins])
    c_ = np.array([amp(s, T) for s in bs]); r = linprog(c_ * M, A_eq=(bp.T * M / p0[:, None]), b_eq=(p0 - ps) / p0, bounds=(0, None), method="highs"); lo = r.fun + amp(st, T); k = np.flatnonzero(r.x > 1e-6); r2 = linprog(-c_ * M, A_eq=(bp.T * M / p0[:, None]), b_eq=(p0 - ps) / p0, bounds=(0, None), method="highs"); hi = -r2.fun + amp(st, T)
    P_(f"{nm:6s} halo 10^{lM}: any density falling outwards, same pull inside and outside 150 kpc: light between {lo:.2f} and {hi:.2f} of the simulated halo's; the lowest is made of balls of " + ", ".join(f"{RB[i]:.0f} kpc ({r.x[i]:.2f} of the mass)" for i in k))
    row = []
    for g in (0., .5, 1.):
        for rs in (.1, .2, .4, .8, 1.5):
            for ed in (1., 2., 4.):
                rho = lambda x: 1 / ((x / (rs * Rv) + 1e-6) ** g * (1 + x / (rs * Rv)) ** (3 - g)); E_ = ed * Rv; s = dsig(rho, edge=E_); m = np.array([m3(rho, min(x, E_)) for x in RT]); f = (pullmean(mt, 30, 300) - pullmean(np.full(len(RT), Ms), 30, 300)) / pullmean(m, 30, 300); pp = [(pullmean(m * f + Ms, *b)) / p for b, p in zip(bins, p0)]; row.append((amp(s * f + st, T), g, rs, ed, pp[0], pp[1], m3(rho, min(Rv, E_)) * f / M))
    row = np.array(row); ok = (abs(row[:, 4] - 1) < .15) & (abs(row[:, 5] - 1) < .15); i = np.flatnonzero(ok)[row[ok][:, 0].argmin()]; low.append(row[i, 0]); j = row[:, 0].argmin()
    P_(f"       plain shapes, same mean pull at 30 to 300 kpc: lowest light with both halves of the pull within 15 per cent {row[i, 0]:.2f} (inner slope {row[i, 1]:.1f}, scale {row[i, 2]:.1f} and edge {row[i, 3]:.0f} virial radii, pull in/out {row[i, 4]:.2f} {row[i, 5]:.2f}, mass {row[i, 6]:.2f}); without that condition {row[j, 0]:.2f} (slope {row[j, 1]:.1f}, scale {row[j, 2]:.1f}, edge {row[j, 3]:.0f}, pull in/out {row[j, 4]:.2f} {row[j, 5]:.2f}, mass {row[j, 6]:.2f})")
P_(f"WORD A: {'NO ROOM' if min(low) > .85 else 'ROOM ONLY BY SHAPE'} (lowest plain shape by class {' '.join(f'{x:.2f}' for x in low)}; line 0.85)")
P_("Added after the word (no vote): halos in two pieces, as KWH1's clock leaves them: round light ones a core on the law of ordinary matter up to r1, nothing, then a shell between r2 and r3 (density falling as 1/r^2); shell mass set by the mean pull at 30 to 300 kpc")
for nm, lM, lms in zip(NAMES, (12.35, 12.75, 13.35), (10.75, 11.0, 11.3)):
    M, Ms = 10 ** lM, 10 ** lms; Rv, c = np.interp(lM, q, rv) * M ** (1 / 3), np.interp(lM, q, cc); H = nfw(M - Ms, Rv, c); st = Ms / np.pi / RM ** 2 / 1e6; T = dsig(H) + st; mt = np.array([m3(H, r) for r in RT]) + Ms; p0 = [pullmean(mt, *k) for k in bins]
    for ft in FT:
        a0 = A0K[ft]; best = (9,)
        for N in (1.3, 2., 3.):
            mh = lambda r: N * Ms * (1 + np.sqrt(1 + 4 * a0 * r ** 2 / (GK * N * Ms))) / 2
            for r1 in (30., 40., 60., 80., 100., 150.):
                r = np.geomspace(1, r1, 200); core = np.interp(np.minimum(RT, r1), r, mh(r)); rc = lambda x: np.where((x < r1) & (x > 1), np.gradient(mh(np.geomspace(1, r1, 200)), np.geomspace(1, r1, 200))[np.clip(np.searchsorted(np.geomspace(1, r1, 200), x), 0, 199)] / 4 / np.pi / np.maximum(x, 1) ** 2, 0.); sc = dsig(rc, edge=r1, n=3000) + mh(1.) / np.pi / RM ** 2 / 1e6
                for r2 in (60., 80., 100., 150., 200., 300.):
                    for r3 in (150., 200., 300., 500., 800., 1200.):
                        if r2 < r1 or r3 <= r2: continue
                        ms = np.clip((RT - r2) / (r3 - r2), 0, 1); sh = lambda x: np.where((x > r2) & (x < r3), 1 / (4 * np.pi * x * x * (r3 - r2)), 0.); pc, psh = pullmean(core, 30, 300), pullmean(ms, 30, 300); f = (pullmean(mt, 30, 300) - pc) / max(psh, 1e-9)
                        if f < 0 or psh < 1e-3: continue
                        pp = [pullmean(core + f * ms, *b) / p for b, p in zip(bins, p0)]
                        if max(abs(pp[0] - 1), abs(pp[1] - 1)) > .15: continue
                        x = amp(sc + f * dsig(sh, edge=r3, n=3000), T)
                        if x < best[0]: best = (x, N, r1, r2, r3, *pp, f / M)
        P_(f"       {nm:6s} [{ft}] lowest light " + (f"{best[0]:.2f} ({best[1]:.1f} star masses, core to {best[2]:.0f}, shell {best[3]:.0f} to {best[4]:.0f} kpc of {best[7]:.2f} of the simulated halo's mass; pull in/out {best[5]:.2f} {best[6]:.2f})" if len(best) > 1 else "no such halo keeps both halves of the pull within 15 per cent"))
open(os.path.join(HERE, "wfi18_room.out"), "w").write("\n".join(OUT) + "\n")

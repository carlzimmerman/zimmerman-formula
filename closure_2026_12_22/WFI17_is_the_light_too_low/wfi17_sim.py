"""WFI17 part 5: the simulated signal once more, from first principles in SI units, by new code: number matching, lone rule, halo profile, stars, neighbours.
Shared with WFI7: the raw UniverseMachine table cut to galaxies above 10^9 (um.pkl), the repaired DESI catalogue, the lens list. No tangential shear is opened.
A halo of the table is known by three numbers: mass inside the virial radius, that radius, highest circular speed. A profile family is right for this only if it gives all three back.
python3 -W ignore -B wfi17_sim.py -> wfi17_sim.out, wfi17_sim.json"""
import os, sys, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI7_equal_mass_by_light")); sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
ST = os.environ["WFI7_STORE"]; G, MS, MPC, CL = 6.6743e-11, 1.98847e30, 3.0856776e22, 2.99792458e8
H0 = 70e3 / MPC; h = .7; A = .842842; PC2 = (MPC / 1e6) ** 2; OUT = []
def P_(s=""): print(s, flush=True); OUT.append(s)
def tz(y, x): return float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(x)))
ED = np.array([60., 75, 95, 120, 150, 190, 240, 300, 400, 550, 750, 1000]) * MPC / 1e3
EB = (10.6, 10.9, 11.2, 11.7); ZC = ((.05, .20), (.05, .25), (.05, .30)); mid = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
zg = np.linspace(0, .5, 5001); ig = 1 / np.sqrt(.3 * (1 + zg) ** 3 + .7); cg_ = np.r_[0, np.cumsum(.5 * (ig[1:] + ig[:-1]) * np.diff(zg))] * CL / H0
def chi(z): return np.interp(z, zg, cg_)                                        # metres
EDGE, CUT, FREE, EIN = "NFW, smooth edge at 2.6 virial radii", "NFW cut at the virial radius", "NFW without an edge", "Einasto, slope 0.18"
FAM = {EDGE: lambda r, c: 1 / (r * (1 + r) ** 2) * (1 + (r / (2.6 * c)) ** 2) ** -2, CUT: lambda r, c: np.where(r <= c * (1 + 1e-9), 1 / (r * (1 + r) ** 2), 0.), FREE: lambda r, c: 1 / (r * (1 + r) ** 2), EIN: lambda r, c: np.exp(-2 / .18 * (r ** .18 - 1))}
CG = np.geomspace(1.5, 60, 60); XG = np.geomspace(2e-3, 60, 160); GOOD = CG > 2.3
class Prof:
    """excess surface density of a halo of scale radius 1 and mass 1 inside c; q: highest circular speed over that at c"""
    def __init__(s, f):
        s.D = np.zeros((len(CG), len(XG))); s.q = np.zeros(len(CG)); th = np.linspace(0, np.pi / 2 - 1e-4, 1200); xx = np.geomspace(1e-4, 60, 700)
        for i, c in enumerate(CG):
            r = np.geomspace(1e-6, c, 6000); g = 4 * np.pi * r ** 3 * f(r, c); m = np.r_[0, np.cumsum(.5 * (g[1:] + g[:-1]) * np.diff(np.log(r)))]; s.q[i] = np.sqrt((m[1:] / r[1:]).max() / (m[-1] / c)); Sg = np.zeros(len(xx))
            if f(np.array([2 * c]), c)[0] == 0:
                for a, x in enumerate(xx):
                    if x < c: l = np.linspace(0, 1, 900) ** 2 * np.sqrt(c * c - x * x); Sg[a] = 2 * tz(f(np.sqrt(x * x + l * l), c), l)
            else:
                t = np.tan(th)
                for a, x in enumerate(xx): Sg[a] = 2 * x * tz(f(x * np.sqrt(1 + t * t), c) * (1 + t * t), th)
            y = 2 * np.pi * xx * xx * Sg; M = np.pi * xx[0] ** 2 * Sg[0] + np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(np.log(xx)))]; s.D[i] = np.interp(np.log(XG), np.log(xx), M / (np.pi * xx * xx) - Sg) / m[-1]
    def conc(s, ratio): return np.interp(np.clip(ratio, s.q[GOOD][0], s.q[-1]), s.q[GOOD], CG[GOOD])
    def at(s, x, c):
        i = np.interp(np.log(c), np.log(CG), np.arange(len(CG))); i0 = np.minimum(i.astype(int), len(CG) - 2); u = i - i0; j = np.clip(np.interp(np.log(x), np.log(XG), np.arange(len(XG))), 0, len(XG) - 1.001); j0 = j.astype(int); v = j - j0
        return (1 - u) * ((1 - v) * s.D[i0, j0] + v * s.D[i0, j0 + 1]) + u * ((1 - v) * s.D[i0 + 1, j0] + v * s.D[i0 + 1, j0 + 1])
    def ring(s, M, rv, c, k=6):
        """area mean of the excess surface density in each ring, kg/m^2"""
        rs = rv / c; o = np.zeros((len(M), len(ED) - 1))
        for b in range(len(ED) - 1):
            for t in (np.arange(k) + .5) / k: o[:, b] += s.at(np.sqrt(ED[b] ** 2 + t * (ED[b + 1] ** 2 - ED[b] ** 2)) / rs, c) / k
        return o * (M / rs ** 2)[:, None]
def nfw(x):
    a = np.where(x < 1, np.arccosh(1 / np.minimum(x, 1 - 1e-12)) / np.sqrt(np.maximum(1 - x * x, 1e-14)), np.arccos(1 / np.maximum(x, 1 + 1e-12)) / np.sqrt(np.maximum(x * x - 1, 1e-14))); return 4 * (np.log(x / 2) + a) / x ** 2 - 2 / (x * x - 1) * (1 - a)
if __name__ == "__main__":
    PR = {k: Prof(f) for k, f in FAM.items()}; x = np.array([.05, .3, .7, 1.5, 4., 9.]); i = 30; c = CG[i]; mu = np.log(1 + c) - c / (1 + c); t = np.interp(np.log(x), np.log(XG), PR[FREE].D[i]) * 4 * np.pi * mu / nfw(x); vm = np.sqrt(.2162166 * c / mu); ok = np.abs(t - 1).max() < .01 and abs(PR[FREE].q[i] / vm - 1) < .002
    P_(f"{'PASS' if ok else 'FAIL'} check (c): own table over the analytic NFW {' '.join(f'{v:.4f}' for v in t)}; highest speed over virial speed {PR[FREE].q[i]:.4f} against {vm:.4f}")
    g, H = pickle.load(open(os.path.join(ST, "um.pkl"), "rb")); U = MPC * A / h; L = 250 * U; pos = np.mod(g["pos"][:, :3].astype(float), 250.) * U; vel = g["pos"][:, 3:].astype(float) * 1e3; M = g["m"].astype(float) / h * MS; rv = g["r"].astype(float) * U / 1e3; vmax = g["v"].astype(float) * 1e3; cen = g["upid"] == -1
    Ea = np.sqrt(.307 / A ** 3 + .693); OmA = .307 / A ** 3 / Ea ** 2; rc = 3 * (H0 * Ea) ** 2 / (8 * np.pi * G); D98 = 18 * np.pi ** 2 + 82 * (OmA - 1) - 39 * (OmA - 1) ** 2; q = np.median((M / (4 * np.pi / 3 * rv ** 3) / rc)[cen]); P_(f"units: mean density inside the virial radius over critical {q:.1f}; Bryan and Norman {D98:.1f} (ratio {q / D98:.4f})")
    D_ = fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data; z, lmd = np.array(D_["Z"], float), np.array(D_["LOGMSTAR"], float); Lk = np.load(os.path.join(ST, "lens_kids.npz")); O2 = np.load(os.path.join(ST, "sums_kids.npz"))["O2"]; Sk = O2[:, 2, :7].sum(1)
    osm = np.log10(g["obs_sm"].astype(float)); order = np.argsort(-osm); rank = np.empty(len(osm)); rank[order] = np.arange(len(osm)) + .5
    import wfi7_grade as WG; sim7 = WG.Sim(); J = {}; Hz = H0 * Ea; rng = np.random.default_rng(2217); u = MS / PC2; top = L * (1 - 1e-12)
    hp = np.mod(H[:, :3], 250) * U; hM = H[:, 3] / h * MS; hr = H[:, 4] * U / 1e3; big = np.flatnonzero(hM > 2e11 * MS); edg = np.r_[0, ED]; ar = np.pi * (ED[1:] ** 2 - ED[:-1] ** 2)
    for cl in range(3):
        V = 2720 / 41252.96 * 4 * np.pi / 3 * (chi(ZC[cl][1]) ** 3 - chi(ZC[cl][0]) ** 3); s = np.sort(lmd[(z > ZC[cl][0]) & (z < ZC[cl][1])])[::-1]; nsky = (np.arange(len(s)) + 1) / V; lm = np.interp(-np.log(rank / (250 * MPC / h) ** 3), -np.log(nsky[::-1]), s[::-1]); P_(f"class {cl}: DESI log star mass {EB[cl]} is {np.interp(EB[cl], lm[order][::-1], osm[order][::-1]):.3f} in the simulation")
        rows = {k: [] for k in FAM}; rows["blind"] = []; NBR, LM, MH = [], [], []
        for ax in range(3):
            o = [a for a in range(3) if a != ax]; seen = rng.random(len(lm)) < .804; hst = np.flatnonzero(seen & (lm >= EB[cl]) & (lm < EB[cl + 1])); can = np.flatnonzero(lm > EB[cl] - .15); Zs = np.mod(pos[:, ax] + vel[:, ax] / Hz, L); T = cKDTree(np.minimum(pos[can][:, o], top), boxsize=L); keep = np.zeros(len(hst), bool)
            for t_, (a, nb) in enumerate(zip(hst, T.query_ball_point(np.minimum(pos[hst][:, o], top), MPC))):
                j = can[nb]; j = j[j != a]; dv = Zs[j] - Zs[a]; dv = np.abs(dv - L * np.round(dv / L)) * Hz; j = j[dv < 1.5e6]; d = pos[j][:, o] - pos[a, o]; d -= L * np.round(d / L); R = np.hypot(d[:, 0], d[:, 1]); keep[t_] = not np.any(np.where(seen[j], lm[j] > lm[a] - .15, (lm[j] > lm[a]) & (R < .3 * MPC)))
            k = hst[keep]; st = 10 ** lm[k] * MS; rat = vmax[k] / np.sqrt(G * M[k] / rv[k]); star = st[:, None] * 2 * np.log(ED[1:] / ED[:-1]) / ar; dm = np.maximum(M[k] - st, .5 * M[k])
            for n_, p in PR.items(): rows[n_].append(p.ring(dm, rv[k], p.conc(rat)) + star)
            rows["blind"].append(PR[EDGE].ring(dm, rv[k], PR[FREE].conc(rat)) + star)
            TB = cKDTree(np.minimum(hp[big][:, o], top), boxsize=L); nn = np.zeros((len(k), len(ED) - 1)); NP = 24; c_ = 6.; tt = np.linspace(0, c_, 300); mt = np.log(1 + tt) - tt / (1 + tt)
            for m_, (a, nb) in enumerate(zip(k, TB.query_ball_point(np.minimum(pos[k][:, o], top), 1.6 * MPC))):          # neighbours as clouds of points, 20 Mpc/h in depth
                j = big[nb]; d3 = hp[j] - pos[a]; d3 -= L * np.round(d3 / L); f = (np.abs(d3[:, ax]) < 20 * U) & ((d3 ** 2).sum(1) > (.02 * MPC) ** 2); j, d3 = j[f], d3[f]
                if not len(j): continue
                rr = np.interp(rng.random((len(j), NP)) * mt[-1], mt, tt) / c_ * hr[j][:, None]; cs, ph = rng.uniform(-1, 1, rr.shape), rng.uniform(0, 2 * np.pi, rr.shape); sn = np.sqrt(1 - cs ** 2); X = d3[:, o[0]][:, None] + rr * sn * np.cos(ph); Y = d3[:, o[1]][:, None] + rr * sn * np.sin(ph); mm = np.histogram(np.hypot(X, Y), edg, weights=np.repeat(hM[j][:, None] / NP, NP, 1))[0]; nn[m_] = (np.cumsum(mm)[:-1] + .5 * mm[1:]) / (np.pi * mid ** 2) - mm[1:] / ar
            sat = ~cen[k]; nn[sat] = 0; NBR.append(nn); LM.append(lm[k]); MH.append(M[k] / MS)
        LM, MH, NBR = np.concatenate(LM), np.concatenate(MH), np.concatenate(NBR); b = np.arange(EB[cl], EB[cl + 1] + .001, .05); q = Lk["kl"] == cl; hs, hm = np.histogram(Lk["lm"][q], b, weights=Sk[q])[0], np.histogram(LM, b)[0]; w = (hs / np.maximum(hm, 1))[np.clip(np.digitize(LM, b) - 1, 0, len(hs) - 1)]; w /= w.sum()
        sv = sim7.weights(cl, Lk["lm"][q], Sk[q]); T7 = sim7.halo(cl, sv); N7 = sim7.halo(cl, sim7.weights(cl, Lk["lm"][q], Sk[q]), kern="N"); O7 = sim7.halo(cl, sv, part="around"); wt = O2[q][:, 2].sum(0) ** 2 / (O2[q][:, 1] ** 2).sum(0); wt[7:] = 0; amp = lambda Y: float((wt * Y * T7).sum() / (wt * T7 * T7).sum()); nb = (w @ NBR) / u; J[cl] = dict(wfi7=T7.tolist())
        P_(f"   lone hosts {len(LM) / 3:.0f} per line of sight; mean log halo mass {np.average(np.log10(MH), weights=w):.3f}, log of the mean {np.log10(np.average(MH, weights=w)):.3f}"); fm = lambda y: " ".join(f"{v_:6.1f}" for v_ in y); P_(f"   {'WFI7':44s} {fm(T7)}"); P_(f"   {'WFI7, cut at the virial radius':44s} {fm(N7)}   over WFI7 {amp(N7):.3f}"); P_(f"   {'neighbours, WFI7':44s} {fm(O7)}"); P_(f"   {'neighbours, here (none for satellites)':44s} {fm(nb)}")
        for n_ in rows: Y = (w @ np.concatenate(rows[n_])) / u + nb; J[cl][n_] = [amp(Y)] + Y.tolist(); P_(f"   {'blind recipe: c of an edgeless NFW, with edge' if n_ == 'blind' else n_:44s} {fm(Y)}   over WFI7 {amp(Y):.3f}; by ring " + " ".join(f"{y:.2f}" for y in Y / T7))
        jk = []                                                                    # scatter of the box: 27 rooms left out in turn is WFI7's; here halves of the lines of sight
    json.dump(J, open(os.path.join(HERE, "wfi17_sim.json"), "w"), indent=0); open(os.path.join(HERE, "wfi17_sim.out"), "w").write("\n".join(OUT) + "\n")

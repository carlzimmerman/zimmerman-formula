#!/usr/bin/env python3
"""LGL1 step 3, the rival: loneliest quenched galaxies of UniverseMachine (Bolshoi-Planck), chosen by LDR3's rule (LGL1_ISO=0.7: nothing within 0.7 dex; its program, followed line by line) with the redshifts, depth and measured share of this lane's lenses, and the light bending round each: its own halo (concentration from its own Vmax), the host halo if it is a satellite, all other halos within 2 Mpc across and 15 Mpc along the line of sight, and its stars. No shear is read. python3 -W ignore -B lgl1_sim.py <axis> <noise dex> [area] [quenched below] -> _external_data/lgl1/sim_*.npz. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgl1_core import *; from lgl1_core import _core; from scipy.spatial import cKDTree; KD = 10; RC = np.exp(np.linspace(np.log(60.), np.log(1000.), 25)); GKPC = 4.30091e-6; mnfw = lambda x: np.log1p(x) - x / (1 + x)
ISO = float(os.environ.get("LGL1_ISO", "1.0")); TAG_ = "" if ISO == 1. else f"_iso{ISO:g}"
def simname(ax, no=0., area="2650", cut=-11., tag=TAG_): return os.path.join(XG, f"sim_{ax}_{no:g}_{area}_{cut:g}{tag}.npz")
def sig(x): x = np.maximum(x, 1e-5); y = np.where(np.abs(x - 1) < 1e-4, 1.0001, x); s = np.sqrt(np.abs(y * y - 1)); return (1 - np.where(y < 1, np.arccosh(1 / np.minimum(y, 1)), np.arccos(1 / np.maximum(y, 1))) / s) / (y * y - 1)
class Nfw:
    """excess surface density of an NFW halo whose centre lies s off the axis, averaged round the ring: table in (ln R / rs, ln s / rs), units of M / (2 pi rs^2 m(c))"""
    def __init__(t):
        t.x = np.linspace(np.log(.02), np.log(100.), 120); t.s = np.linspace(np.log(.02), np.log(400.), 140); lr = np.linspace(np.log(1e-3), np.log(100.), 700); r = np.exp(lr); ph = (np.arange(96) + .5) * np.pi / 96; t.T = np.zeros((len(t.s) + 1, len(t.x)))
        for i in range(len(t.s) + 1):
            s = 0. if i == 0 else np.exp(t.s[i - 1]); d = np.sqrt(np.maximum(r[:, None] ** 2 + s * s - 2 * r[:, None] * s * np.cos(ph), 0)); S = sig(d).mean(1); f = S * r * r; I = S[0] * r[0] ** 2 / 2 + np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(lr))]; t.T[i] = np.interp(t.x, lr, 2 * I / r ** 2 - S)
    def __call__(t, M, rs, c, s=None):
        A = (M / (2 * np.pi * rs ** 2 * mnfw(c)) / 1e6)[:, None]; u = np.clip((np.log(RC)[None] - np.log(rs)[:, None] - t.x[0]) / (t.x[1] - t.x[0]), 0, len(t.x) - 1.001); i = u.astype(int); u = u - i
        if s is None: return A * ((1 - u) * t.T[0][i] + u * t.T[0][i + 1])
        v = np.clip((np.log(np.maximum(s, 1e-3) / rs) - t.s[0]) / (t.s[1] - t.s[0]), 0, len(t.s) - 1.001); j = v.astype(int); v = (v - j)[:, None]; j = j[:, None] + 1; return A * ((1 - v) * ((1 - u) * t.T[j, i] + u * t.T[j, i + 1]) + v * ((1 - u) * t.T[j + 1, i] + u * t.T[j + 1, i + 1]))
def conc(M, R, V):
    """NFW concentration from Vmax over Vvir"""
    g = np.exp(np.linspace(np.log(2.2), np.log(60), 400)); y = np.sqrt(.21622 * g / mnfw(g)); return np.interp(np.clip(V / np.sqrt(GKPC * M / R), y[0], y[-1]), y, g)
if __name__ == "__main__":
    ax, no = int(sys.argv[1]), float(sys.argv[2]); area = sys.argv[3] if len(sys.argv) > 3 else "2650"; cut = float(sys.argv[4]) if len(sys.argv) > 4 else -11.
    K_ = _core(); sys.path.insert(0, os.path.join(CG, "WFI2_same_average_company")); import wfi2_lib as W2, ldr1_a4 as A4; h_ = np.load(os.path.join(RP, "_external_data", "ldr1", "hosts.npz")); L = lenses(); k = L["lone" if ISO == 1. else "lone7"] & L["red"]; Sz, Sl = L["z"][k], L["lm"][k]; zc, lim, meas = L["zc"], L["lim"], float(L["meas"])
    raw = W2.cat(); raw[3] = h_["lmD"]; W2.cat = lambda: raw; W2.AREA = float(area); A4.lower(W2, area); g = W2.simcat(); g["obs_sm"] = g["obs_sm"] * 10 ** (no * np.random.default_rng(7).standard_normal(len(g))).astype(np.float32); sc = W2.scales(g)["far"]; lm = W2.remap(np.log10(g["obs_sm"].astype(float)), sc)
    hh, a, Om, BOX = .678, .842842, .307, 250.; VH = 100 * np.sqrt(Om / a ** 3 + 1 - Om) * a; kpc = 1e3 * a / hh; ss = np.log10(np.maximum(g["obs_sfr"], 1e-6)) - np.log10(g["obs_sm"].astype(float)); rng = np.random.default_rng(4000 + ax); o = [i for i in range(3) if i != ax]; X = g["pos"][:, o].astype(float) % BOX; s = (g["pos"][:, ax] + g["pos"][:, 3 + ax] / VH) % BOX; w = lambda x: x - BOX * np.round(x / BOX)
    H = np.flatnonzero((lm >= EB[0]) & (lm < EB[-1]) & (ss < cut)); e = np.arange(EB[0], EB[-1] + .001, .1); pool = [Sz[(Sl >= x) & (Sl < y)] for x, y in zip(e[:-1], e[1:])]; tb = np.clip(((lm[H] - EB[0]) / .1).astype(int), 0, len(pool) - 1)
    q = 1000. / kpc; f = q / (2000. / VH); Q = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * f, BOX * f * (1 - 1e-6))]; J_ = np.flatnonzero(lm > 9.2); T = cKDTree(Q[J_], boxsize=[BOX, BOX, BOX * f]); I, J = [], []
    for i0 in range(0, len(H), 4000): nb = T.query_ball_point(Q[H[i0:i0 + 4000]], q * 2 ** .5 * 1.0001, workers=2); n = np.array([len(x) for x in nb]); I.append(np.repeat(np.arange(i0, i0 + len(n)), n)); J.append(J_[np.concatenate([np.array(x, int) for x in nb])])
    I, J = np.concatenate(I), np.concatenate(J); R = np.sqrt((w(X[J] - X[H[I]]) ** 2).sum(1)) * kpc; dv = w(s[J] - s[H[I]]) * VH; k = (J != H[I]) & (R < 1000) & (np.abs(dv) < 1500); I, J, R, dv = I[k], J[k], R[k], dv[k]; d = lm[J] - lm[H[I]]; many = np.bincount(I[d > -ISO], minlength=len(H)) > 6; ln = np.zeros(len(H)); com = np.zeros(len(H))
    for t in range(KD):
        ms = rng.random(len(lm)) < meas; z = np.zeros(len(H))
        for b in range(len(pool)): u = tb == b; z[u] = rng.choice(pool[b], u.sum())
        out = ~ms[H] | many; out[I[ms[J] & (d > -ISO)]] = True; out[I[~ms[J] & (d > -.4) & (R < 300)]] = True; ln += ~out; k = ~out[I] & ms[J] & (d <= -ISO) & (lm[J] > np.interp(z, zc, lim)[I]) & (R < 300); com += np.bincount(I[k], minlength=len(H))
    # the light bending round each host that ever counts
    u = np.flatnonzero(ln > 0); hi = H[u]; M, Rv, V = g["m"].astype(float) / hh, g["r"].astype(float) * a / hh, g["v"].astype(float); nf = Nfw(); c_ = conc(M, Rv, V); rs = Rv / c_; cen = g["upid"] == -1; own = nf(M[hi], rs[hi], c_[hi]); D3 = g["pos"][:, :3].astype(float) % BOX; id_ = {int(x): i for i, x in enumerate(g["id"])}; hs = np.array([-1 if cen[i] else id_.get(int(g["upid"][i]), -2) for i in hi]); sat = hs >= 0; host = np.zeros_like(own); y = hs[sat]
    if sat.any(): host[sat] = nf(np.maximum(M[y] - M[hi[sat]], 1e9), rs[y], c_[y], np.sqrt((w(X[y] - X[hi[sat]]) ** 2).sum(1)) * kpc)
    CE = np.flatnonzero(cen); TC = cKDTree(X[CE], boxsize=BOX); nbr = np.zeros_like(own)
    for i0 in range(0, len(hi), 500):
        b = hi[i0:i0 + 500]; v = TC.query_ball_point(X[b], 2000 / kpc, workers=2); n = np.array([len(x) for x in v]); I_ = np.repeat(np.arange(len(b)), n); J2 = CE[np.concatenate([np.array(x, int) for x in v])]; k = (J2 != b[I_]) & (J2 != hs[i0:i0 + 500][I_]) & (np.abs(w(D3[J2, ax] - D3[b[I_], ax])) * kpc < 15000); I_, J2 = I_[k], J2[k]; vv = nf(M[J2], rs[J2], c_[J2], np.sqrt((w(X[J2] - X[b[I_]]) ** 2).sum(1)) * kpc); nbr[i0:i0 + 500] = np.array([np.bincount(I_, vv[:, r], len(b)) for r in range(len(RC))]).T
    np.savez(simname(ax, no, area, cut), RC=RC, lm=lm[hi], lone=ln[u] / KD, com=com[u] / np.maximum(ln[u], 1), mv=np.log10(M[hi]), c=c_[hi], cen=cen[hi], lost=hs == -2, own=own.astype(np.float32), host=host.astype(np.float32), nbr=nbr.astype(np.float32)); W_ = ln[u] / KD
    print(f"axis {ax} noise {no:g} area {area} cut {cut:g}: quenched {len(H):,}, lone per placing {W_.sum():.0f}, satellites among them {np.average(~cen[hi], weights=W_):.3f}; median log halo mass / concentration by star mass " + ", ".join(f"{np.median(np.log10(M[hi])[(lm[hi] >= p) & (lm[hi] < r)]):.2f} / {np.median(c_[hi][(lm[hi] >= p) & (lm[hi] < r)]):.1f}" for p, r in zip(EB[:-1], EB[1:])), flush=True)

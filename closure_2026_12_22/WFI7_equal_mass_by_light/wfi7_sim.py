"""WFI7 step 1: lone galaxies of UniverseMachine (Bolshoi-Planck, z 0.19), chosen by the sky's rule at the sky's number per volume, and the light they bend, surroundings included. No shear is read.
One distance scale: every length and mass of the box goes from 1/h units to H0 = 70. python3 -W ignore -B wfi7_sim.py <area> [extra scatter in log star mass] -> STORE/sim_<area>[_<scatter>].npz, wfi7_sim*.out; ... <area> 0 strict: adds the hosts lone by 0.5 dex to that file, same draws"""
from wfi7_lib import *; import pickle, time
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
BOX, SA, OM = 250., .842842, .307; KP = 1e3 * SA / .7; VH = 100 * np.sqrt(OM / SA ** 3 + 1 - OM) * SA; NDR = 4      # kpc (H0 70) per comoving Mpc/h; km/s per comoving Mpc/h; draws of the measured share
def base():
    """galaxies above log 9.0 and halos above 1e10 Msun/h, from the raw catalogue"""
    p = os.path.join(STORE, "um.pkl")
    if not os.path.exists(p):
        d = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), DT, "r"); g, h = [], []
        for i in range(0, len(d), 1000000): x = np.array(d[i:i + 1000000]); x = x[(x['flags'] & 16) == 0]; g.append(x[x['obs_sm'] > 1e9]); y = x[(x['upid'] == -1) & (x['m'] > 1e10)]; h.append(np.c_[y['pos'][:, :3], y['m'], y['r'], y['v']].astype('f8'))
        g = np.concatenate(g); pickle.dump(({k: g[k] for k in ("id", "upid", "pos", "m", "r", "v", "obs_sm", "obs_sfr")}, np.concatenate(h)), open(p, "wb"), 4)
    return pickle.load(open(p, "rb"))
def kernel(tau):
    p = os.path.join(STORE, f"kernel_{tau}.pkl")
    if not os.path.exists(p): pickle.dump(Kernel(tau), open(p, "wb"), 4)
    return pickle.load(open(p, "rb"))
def scales(c, a, area):
    """rank of simulated star mass -> DESI's star mass, by number per volume inside each class's own redshifts; both volumes with H0 70"""
    ms = (c["fl"] == 0) | (c["fl"] == -1); out = []
    for i in range(NC): V = (DC(ZC[i][1]) ** 3 - DC(ZC[i][0]) ** 3) * area / 41252.96 * 4 * np.pi / 3; m = (c["z"] > ZC[i][0]) & (c["z"] < ZC[i][1]); t = np.arange(EB[i] - .25, 11.91, .05); n = np.array([np.sqrt((m & (c["lm"] > x)).sum() * (m & ms & (c["lm"] > x)).sum() / MEAS) for x in t]) / V * (BOX / .7) ** 3; out.append((np.interp(n, np.arange(1, len(a) + 1), a), t))
    return out
def remap(x, sc): p, t = sc; return np.where(x < p[0], -9., np.where(x > p[-1], t[-1] + (x - p[-1]), np.interp(x, p, t)))
def loners(P, V, lm, i, ax, ms, iso=ISO):
    """lone hosts of class i along axis ax; lm on DESI's scale; ms: who has a measured redshift"""
    o = [y for y in range(3) if y != ax]; X = P[:, o] % BOX; s = (P[:, ax] + V[:, ax] / VH) % BOX; H = np.flatnonzero(ms & (lm >= EB[i]) & (lm < EB[i + 1])); S = np.flatnonzero(lm > EB[i] - iso - .001); rp = 1000. / KP; T = cKDTree(X[S], boxsize=BOX); ok = np.ones(len(H), bool)
    for t, v in enumerate(T.query_ball_point(X[H], rp, workers=3)):
        j = S[np.array(v, int)]; h = H[t]; j = j[j != h]; dl = s[j] - s[h]; dl -= BOX * np.round(dl / BOX); k = np.abs(dl * VH) < WV; d = lm[j] - lm[h]
        if np.any(k & ms[j] & (d > -iso)): ok[t] = False; continue
        q = k & ~ms[j] & (d > 0)
        if q.any(): dx = X[j[q]] - X[h]; dx -= BOX * np.round(dx / BOX); ok[t] = not np.any((dx ** 2).sum(1) < (300 / KP) ** 2)
    return H[ok]
def light(K, g, h, H, ax, ms_, sat, hid, depth=20., reach=3500.):
    """[host, radius] of: own halo and stars; other halos above 1e11 Msun/h; other halos of 1e10 to 1e11"""
    o = [y for y in range(3) if y != ax]; P = h[:, :3]; X = P[:, o] % BOX; T = cKDTree(X, boxsize=BOX); M, Rv = h[:, 3] / .7, h[:, 4] * SA / .7; cc = K.conc(M, Rv, h[:, 5]); q = g["pos"][H][:, :3].astype(float); m, r = g["m"][H].astype(float) / .7, g["r"][H].astype(float) * SA / .7; own = K(np.maximum(m - ms_, .5 * m), r, K.conc(m, r, g["v"][H].astype(float)), np.zeros(len(H))) + ms_[:, None] / np.pi / RM ** 2 / 1e6; big, small = np.zeros((2, len(H), len(RM)))
    for a in range(0, len(H), 1500):
        s = slice(a, a + 1500); nb = T.query_ball_point(q[s][:, o] % BOX, reach / KP, workers=3); n = np.array([len(x) for x in nb]); I = np.repeat(np.arange(len(n)), n); J = np.concatenate([np.array(x, int) for x in nb]); dz = P[J, ax] - q[s][I, ax]; dz -= BOX * np.round(dz / BOX); k = (np.abs(dz) < depth) & (J != np.where(sat[s], -1, hid[s])[I]); I, J = I[k], J[k]
        d = X[J] - q[s][I][:, o]; d -= BOX * np.round(d / BOX); y = np.sqrt((d ** 2).sum(1)) * KP; W = np.where(sat[s][I] & (J == hid[s][I]), np.maximum(M[J] - m[s][I], .2 * M[J]), M[J]); v = K(W, Rv[J], cc[J], y); L = h[J, 3] < 1e11
        for f, tgt in ((~L, big), (L, small)): tgt[s] += np.array([np.bincount(I[f], v[f, k_], len(n)) for k_ in range(len(RM))]).T
    return own, big, small
if __name__ == "__main__":
    area = float(sys.argv[1]) if len(sys.argv) > 1 else AREA; sc_ = float(sys.argv[2]) if len(sys.argv) > 2 else 0.; ST = len(sys.argv) > 3; tag = f"{area:.0f}" + (f"_{sc_}" if sc_ else ""); T0 = time.time(); OUT = []
    def P_(s): print(s, flush=True); OUT.append(s)
    g, h = base(); c = cat(); x = np.log10(g["obs_sm"].astype(float)) + sc_ * np.random.default_rng(70).standard_normal(len(g["obs_sm"])); a = np.sort(x)[::-1]; sc = scales(c, a, area); Pos, Vel = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); cen = g["upid"] == -1; K = {k: kernel(k) for k in (2.6, None)}
    th = cKDTree(h[:, :3] % BOX, boxsize=BOX); ho = {}; idc = np.flatnonzero(cen); ix = dict(zip(g["id"][idc].tolist(), idc.tolist())); par = np.array([ix.get(u, -1) for u in g["upid"].tolist()]); par[cen] = np.flatnonzero(cen); up = np.where(par >= 0, par, np.arange(len(x))); hid = th.query(Pos[up] % BOX)[1]                   # row of the halo a galaxy lives in
    P_(f"area {area:.0f}: DESI star mass {EB} is simulated log star mass " + " | ".join(" ".join(f"{np.interp(e, s[1], s[0]):.3f}" for e in EB if e >= EB[i] - .01) for i, s in enumerate(sc)) + f"; simulated galaxies {len(x):,}, halos {len(h):,}; satellites whose host has no galaxy above 1e9: {(~cen & (par < 0)).sum()}")
    R = {}; rng = np.random.default_rng(7)
    if ST: R = dict(np.load(os.path.join(STORE, f"sim_{tag}.npz")))
    for i in range(NC):
        lm = remap(x, sc[i])
        for ax in range(3):
            if ST:
                D = [loners(Pos, Vel, lm, i, ax, rng.random(len(x)) < MEAS, .5) for _ in range(NDR)]; H = R[f"{i}{ax}_id"]; R[f"{i}{ax}_strict"] = sum(np.isin(H, d).astype(int) for d in D); assert all(np.isin(d, H).all() for d in D); P_(f"class {i} axis {ax}: of the lone hosts {R[f'{i}{ax}_strict'].sum() / R[f'{i}{ax}_mult'].sum():.2f} are lone by 0.5 dex"); continue
            D = [loners(Pos, Vel, lm, i, ax, rng.random(len(x)) < MEAS) for _ in range(NDR)]; H = np.unique(np.concatenate(D)); mult = sum(np.isin(H, d).astype(int) for d in D); ms_ = 10 ** lm[H]; sat = ~cen[H] & (par[H] >= 0); key = f"{i}{ax}"
            for nm, k in K.items(): R[f"{key}_{'B' if nm else 'N'}"] = np.stack(light(k, g, h, H, ax, ms_, sat, hid[H])).astype("f4")
            R.update({key + "_mult": mult, key + "_lm": lm[H], key + "_sat": ~cen[H], key + "_M": g["m"][H] / .7, key + "_ss": np.log10(np.maximum(g["obs_sfr"][H], 1e-6)) - x[H], key + "_xyz": Pos[H], key + "_id": H})
            P_(f"class {i} axis {ax}: lone hosts per draw {np.mean([len(d) for d in D]):.0f} of {((lm >= EB[i]) & (lm < EB[i + 1])).sum()}, satellites {np.average(~cen[H], weights=mult):.3f}, mean log halo mass {np.log10(np.average(g['m'][H] / .7, weights=mult)):.2f}; {time.time() - T0:.0f} s")
    np.savez(os.path.join(STORE, f"sim_{tag}.npz"), **R); open(os.path.join(HERE, "wfi7_sim" + ("" if tag == "2720" else "_" + tag) + ("_strict" if ST else "") + ".out"), "w").write("\n".join(OUT) + "\n")

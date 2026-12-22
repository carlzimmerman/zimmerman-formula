"""Step 6: the simulated universe on the same ground. UniverseMachine DR1 (Bolshoi-Planck, a = 0.842842), quiescent lone hosts, star masses put on DESI's scale by number per volume,
one lone rule by star mass (0.5 dex) as in the real second pass. Imitated: 20 per cent of galaxies without a redshift, hosts dropped if an unmeasured one that bright lies within 300 kpc, and the survey's depth.
usage: b7_sim.py reduce | pairs area tag | fit footing nboot tag. Area 3100 sq deg from b9_area.txt; 3833 is the older lanes' figure"""
from b_fit import *
from scipy.spatial import cKDTree
import time
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
A = .842842; HH = .678; BOX = 250.; OM = .307; HZ = 100 * HH * np.sqrt(OM / A ** 3 + 1 - OM)
def reduce():
    d = np.memmap(F_UM, DT, "r"); o = []
    for i in range(0, len(d), 1000000):
        x = d[i:i + 1000000]; x = x[(x["obs_sm"] > 10 ** 8.7) & ((x["flags"] & 16) == 0)]; o.append(np.c_[x["pos"], np.log10(x["obs_sm"]), np.log10(np.maximum(x["obs_sfr"], 1e-9)), x["upid"] >= 0].astype("f4"))
    o = np.concatenate(o); np.save(os.path.join(CACHE, "um.npy"), o); print("simulated galaxies kept", len(o), "of", len(d))
def depth(area):
    """number per volume, and the star mass seen at the survey's limit against redshift"""
    c = read_desi()
    b1 = np.load(os.path.join(CACHE, "b1.npz")); lm = c["LOGMSTAR"].copy(); f1 = c["Z_ASSIGNED_FLAG"] == -1; red = c["QUIESCENT"] == 1
    for col, B in ((red, b1["dred"]), (~red, b1["dblue"])): q = f1 & col; lm[q] = lm[q] + B[0] + B[1] * (lm[q] - 11) + B[2] * (c["Z"][q] - .1)
    z = c["Z"]; zc = np.arange(.025, .165, .01); lim = []
    for x in zc: q = c["meas"] & (np.abs(z - x) < .005) & (c["APP_MAG_R"] > 19.2) & (c["APP_MAG_R"] < 19.5) & (lm > 6); lim.append(np.median(lm[q]))
    t = np.arange(9.9, 12.01, .05); V = area / 41252.96 * 4 * np.pi / 3 * (dcom(.16) ** 3 - dcom(.02) ** 3); g = (z > .02) & (z < .16); ms = c["meas"]; sh = ms.mean(); n = np.array([np.sqrt((g & (lm > x)).sum() * (g & ms & (lm > x)).sum() / sh) for x in t]) / V
    return area, zc, np.array(lim), t, n
def pairs(area, tag):
    t0 = time.time(); g = np.load(os.path.join(CACHE, "um.npy")).astype(float); area, zc, lim, t, n = depth(area); srt = np.sort(g[:, 6])[::-1]; Vs = (BOX / HH) ** 3; raw = np.interp(n * Vs, np.arange(1, len(srt) + 1), srt)
    lm = np.where(g[:, 6] < raw[0], t[0] + g[:, 6] - raw[0], np.where(g[:, 6] > raw[-1], t[-1] + g[:, 6] - raw[-1], np.interp(g[:, 6], raw, t))); print(f"catalogue area {area:.0f} sq deg; star-mass step DESI less simulation at 10.3, 10.8, 11.2, 11.6: " + " ".join(f"{np.interp(x, raw, t)-x:+.2f}" for x in (10.3, 10.8, 11.2, 11.6)))
    k = lm > 8.8; g, lm = g[k], lm[k]; red = (g[:, 7] - g[:, 6]) < -11; b1 = np.load(os.path.join(CACHE, "b1.npz")); rng = np.random.default_rng(8); O = []; off = 0
    print("share quiescent per bin " + " ".join(f"{red[(lm>=a)&(lm<b)].mean():.2f}" for a, b in zip(EDGES[:-1], EDGES[1:])))
    for ax in range(3):
        o = [a for a in range(3) if a != ax]; xy = np.mod(g[:, o], BOX); xz = g[:, ax]; vz = g[:, 3 + ax]; meas = rng.random(len(lm)) < .804; T = cKDTree(xy, boxsize=BOX); H = np.flatnonzero(meas & red & (lm >= 10.3) & (lm < 11.8)); zt = np.zeros(len(H))
        for b in range(NB):          # each simulated host takes the redshift of a real lone host of its bin: sets how faint its companions may be
            q = (b1["lm"] >= EDGES[b]) & (b1["lm"] < EDGES[b + 1]) & b1["red"] & b1["lone_m"] & np.isfinite(b1["wv"]); w = (lm[H] >= EDGES[b]) & (lm[H] < EDGES[b + 1]); zt[w] = rng.choice(b1["z"][q], w.sum())
        lz = np.interp(zt, zc, lim); I, J = [], []
        for a in range(0, len(H), 4000):
            nb = T.query_ball_point(xy[H[a:a + 4000]], 1. / A * HH, workers=1); c = np.array([len(x) for x in nb]); i = np.repeat(np.arange(a, a + len(c)), c); j = np.concatenate([np.asarray(x, int) for x in nb]); dx = (xz[j] - xz[H[i]] + BOX / 2) % BOX - BOX / 2; dv = vz[j] - vz[H[i]] + A * HZ * dx / HH; s = (j != H[i]) & (np.abs(dv) < 2000); I.append(i[s]); J.append(j[s])
        # hosts with an unmeasured galaxy that bright near by on the sky, at any depth of the box
            # (only galaxies above the host's mass less 0.5 dex matter)
        I, J = np.concatenate(I), np.concatenate(J); dxy = (xy[J] - xy[H[I]] + BOX / 2) % BOX - BOX / 2; R = np.hypot(*dxy.T) * A / HH * 1e3; dv = vz[J] - vz[H[I]] + A * HZ * ((xz[J] - xz[H[I]] + BOX / 2) % BOX - BOX / 2) / HH
        big = lm[J] > lm[H[I]] - .5; bad = np.zeros(len(H), bool); bad[I[big & meas[J] & (np.abs(dv) < 1500)]] = True; bad[I[big & ~meas[J] & (R < 300)]] = True
        hidden = np.zeros(len(H), bool); hidden[I[big & ~meas[J] & (np.abs(dv) < 1500) & (R >= 300)]] = True
        k = ~bad[I] & meas[J] & ~big & (R >= 30) & (R < 300) & (lm[J] > lz[I]); O.append(np.c_[off + I[k], R[k], lm[H[I[k]]], dv[k], lm[J[k]] - lm[H[I[k]]]]); off += len(H)
        print(f"axis {ax}: red hosts {len(H)}, lone {(~bad).sum()} (of these with a hidden big neighbour at 300 to 1000 kpc {(hidden&~bad).sum()/(~bad).sum():.2f}); lone per bin " + " ".join(str((~bad & (lm[H] >= a) & (lm[H] < b)).sum()) for a, b in zip(EDGES[:-1], EDGES[1:])) + f"  [{time.time()-t0:.0f} s]", flush=True)
    np.save(os.path.join(CACHE, f"um_pairs{tag}.npy"), np.concatenate(O))
def dofit(ft, nb, tag):
    p = np.load(os.path.join(CACHE, f"um_pairs{tag}.npy")); mod = Model(A0[ft]); L, D, s, g, lmh, n = [], [], [], [], [], []
    for b in range(NB):
        q = p[(p[:, 2] >= EDGES[b]) & (p[:, 2] < EDGES[b + 1])]; hs, inv = np.unique(q[:, 0], return_inverse=True)
        if len(hs) > 6000: keep = np.random.default_rng(b).permutation(len(hs))[:6000]; m = np.isin(inv, keep); q = q[m]; hs, inv = np.unique(q[:, 0], return_inverse=True)
        x = fit(q[:, 3], q[:, 1], q[:, 2], inv, mod, full=True); L.append(x["lnN"]); s.append(x["sig"]); g.append(x["g"]); n.append((x["nh"], x["np"])); lmh.append(q[np.unique(inv, return_index=True)[1], 2].mean()); D.append([y["lnN"] for y in boot(q[:, 3], q[:, 1], q[:, 2], inv, mod, nb, np.random.default_rng([b, 9]))])
        print(f"{ft} bin {b}: hosts {n[-1][0]}, pairs {n[-1][1]}, slopes {g[-1][0]:.2f} {g[-1][1]:.2f}, floor {np.round(x['f'],2)}, speed {s[-1]:.0f} km/s, N_halo {np.exp(L[-1]):.2f} +- {np.exp(L[-1])*np.std(D[-1]):.2f}", flush=True)
    np.savez(os.path.join(CACHE, f"um_{ft}{tag}.npz"), lnN=L, dN=np.array(D).T, sig=s, lm=lmh, n=n)
if __name__ == "__main__":
    if sys.argv[1] == "reduce": reduce()
    elif sys.argv[1] == "pairs": pairs(float(sys.argv[2]), sys.argv[3])
    else: dofit(sys.argv[2], int(sys.argv[3]), sys.argv[4])

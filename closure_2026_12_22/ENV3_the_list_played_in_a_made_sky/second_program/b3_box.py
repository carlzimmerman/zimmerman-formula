#!/usr/bin/env python3
"""Step 2. b3_box.py read : the simulated box reduced to galaxies (with their hosts) and hosts; star masses by number per volume on the list's scale -> scratch box.npz
         b3_box.py env AXIS : excess surface density round every galaxy from every other halo, seen along AXIS -> scratch env_AXIS.npy     No theory, no light-bending data."""
from b3lib import *; import time
T0 = time.time(); LM0 = 8.7; ZW = 40.; NR = 28; EE = np.geomspace(.018, 5.2, NR + 1); RG = np.sqrt(EE[1:] * EE[:-1]); LGM = np.arange(10.1, 15.61, .15); ND = 72; LD0 = np.log(.003); DLD = np.log(9.5 / .003) / ND; NLIGHT = 7   # lightest seven classes: below 1e11 Msun/h
def kernels(cf):
    x = np.geomspace(1e-3, 30, 440); xm = np.sqrt(x[1:] * x[:-1]); f = (np.arange(ND * 3) + .5) / 3; d = np.exp(LD0 + DLD * f); o = np.zeros((len(LGM), ND, NR), "f4")
    fr = np.zeros((len(d), NR + 1, len(xm) + 1))                                   # share of an annulus x round the halo that lies within E of the lens, halo at distance d
    for i, dd in enumerate(d): c = (xm[None] ** 2 + dd ** 2 - EE[:, None] ** 2) / (2 * xm[None] * dd); fr[i, :, 1:] = np.arccos(np.clip(c, -1, 1)) / np.pi; fr[i, :, 0] = EE > dd
    for m, lg in enumerate(LGM):
        M2 = enc3(halo_m3(10 ** lg, cf), x) * np.pi * x ** 2; dM = np.r_[M2[0], np.diff(M2)]; C = fr @ dM; S = np.diff(C, axis=1) / (np.pi * np.diff(EE ** 2)); A = (C[:, :-1] + S * np.pi * (RG ** 2 - EE[:-1] ** 2)) / (np.pi * RG ** 2)
        o[m] = (A - S).reshape(ND, 3, NR).mean(1)
    return o
def read():
    P = Out("b3_box"); C = np.load(os.path.join(W, "counts.npz"))
    DT = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("uparent_dist", "f4"), ("pos", "f4", (6,)), ("vmp", "f4"), ("lvmp", "f4"), ("mp", "f4"), ("m", "f4"), ("v", "f4"), ("r", "f4"), ("rank1", "f4"), ("rank2", "f4"), ("ra", "f4"), ("rarank", "f4"), ("A_UV", "f4"), ("sm", "f4"), ("icl", "f4"), ("sfr", "f4"), ("obs_sm", "f4"), ("obs_sfr", "f4"), ("obs_uv", "f4"), ("empty", "f4")], align=True)
    mm = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), dtype=DT, mode="r"); hid, hp, hm, G = [], [], [], []
    for i in range(0, len(mm), 2000000):
        b = np.array(mm[i:i + 2000000]); c = (b["upid"] == -1) & (b["m"] > 1e10); hid.append(b["id"][c]); hp.append(b["pos"][c, :3]); hm.append(b["m"][c]); s = b["sm"] > 10 ** 7.8; G.append(b[s][["id", "upid", "pos", "mp", "m", "sm"]])
    hid = np.concatenate(hid); hp = np.concatenate(hp).astype("f8") % 250.; hm = np.concatenate(hm).astype("f8") / HB; o = np.argsort(hid); hid, hp, hm = hid[o], hp[o], hm[o]; G = np.concatenate(G)
    rng = np.random.default_rng(3101); s = np.log10(G["sm"].astype("f8")) + rng.normal(0, .10, len(G)); o = np.argsort(-s); vol = (250 / HB) ** 3
    me = np.r_[C["Mc"] - .05, C["Mc"][-1] + .05]; cum = np.r_[np.cumsum((C["phi"] * .1)[::-1])[::-1], 0] * vol; rk = np.arange(len(o)) + .5; lm = np.full(len(o), -9.); lm[o] = np.interp(np.log(rk), np.log(np.maximum(cum[::-1], .3)), me[::-1], right=-9)
    k = lm > LM0; P(f"galaxies above 10^{LM0} on the list's scale: {k.sum()}; middle move from the box's own star mass at 9.5, 10, 10.5, 11:", fm([np.median((lm - s)[k & (abs(lm - x) < .05)]) for x in (9.5, 10, 10.5, 11.)])); G = G[k]; lm = lm[k]; sat = G["upid"] != -1
    look = np.where(sat, G["upid"], G["id"]); h = np.clip(np.searchsorted(hid, look), 0, len(hid) - 1); good = hid[h] == look; P(f"without a host above 1e10 Msun/h: {(~good).sum()} (centrals {(~good & ~sat).sum()}); hosts {len(hid)}"); h = np.where(good, h, -1)
    p = G["pos"][:, :3].astype("f8") % 250.; d = p - hp[h]; d -= 250 * np.round(d / 250); d3 = np.where(good & sat, np.sqrt((d ** 2).sum(1)) / HB * AB, 0.); m = G["m"].astype("f8") / HB
    P("satellites, share by star mass 9, 9.5, 10, 10.5, 11:", fm([sat[abs(lm - x) < .1].mean() for x in (9, 9.5, 10, 10.5, 11)], 3))
    B = np.load(os.path.join(NWT, "NWT31R_blind_review", "cache", "bias.npz")); lg = np.log10(hm); bi = np.interp(np.log10(hm * HB), B["g"], B["b"]); ext = np.interp(lg, LGM, [halo_m3(10 ** x)[-1] / 10 ** x for x in LGM]); rho = 2.7754e11 * OM0 * 250. ** 3 / HB; lt = lg < LGM[NLIGHT] - .075
    fb = (hm * ext * bi).sum() / rho; low = (hm * ext * bi)[lt].sum() / rho; kap = 1 + (1 - fb) / low; P(f"matter in hosts above 1e10 Msun/h: {hm.sum()/rho:.3f} of all, {(hm*ext).sum()/rho:.3f} with the soft edges; weighted with the bias {fb:.3f}, light ones {low:.3f}: each light host stands for {kap:.2f} of itself")
    np.savez(os.path.join(W, "box.npz"), p=p, v=G["pos"][:, 3:].astype("f8"), lm=lm, sat=sat, m=m, mp=np.maximum(G["mp"].astype("f8") / HB, m), h=h, d3=d3, mh=np.where(h >= 0, hm[h], m), hp=hp, hm=hm, kap=kap, sm=np.log10(G["sm"])); P.save()
def env(ax, part, npart):
    B = np.load(os.path.join(W, "box.npz")); T = [i for i in range(3) if i != ax]; hp, hm = B["hp"], B["hm"]; nc = 100; cs = 250. / nc; w = lambda q: np.minimum(q, 249.9999)
    c = (w(hp[:, T[0]]) / cs).astype("i8") * nc + (w(hp[:, T[1]]) / cs).astype("i8"); o = np.argsort(c, kind="stable"); st = np.searchsorted(c[o], np.arange(nc * nc + 1)).astype("i8"); hb = np.clip(np.round((np.log10(hm) - LGM[0]) / .15), 0, len(LGM) - 1).astype("i4")
    f4 = lambda a: np.ascontiguousarray(a, "f4"); K = [np.ascontiguousarray(kernels(cf)) for cf in (1., .8, 1.2)]; lib = cc("b3_env"); D = ctypes.c_double; print(f"kernels {time.time()-T0:.0f} s", flush=True)
    H = [f4(w(hp[o, i])) for i in (T[0], T[1], ax)] + [np.ascontiguousarray(hb[o], "i4"), f4(hm[o] / 10 ** LGM[hb[o]]), np.ascontiguousarray(o, "i4")]; h = B["h"]; hw = np.where(B["sat"] & (h >= 0), np.maximum(hm[h] - B["m"], 0) / 10 ** LGM[hb[h]], 0)
    q = np.arange(len(h))[part::npart]; cc_ = (w(B["p"][q, T[0]]) / cs).astype("i8") * nc + (w(B["p"][q, T[1]]) / cs).astype("i8"); q = q[np.argsort(cc_)]; out = np.zeros((len(q), 5, NR), "f4")
    for i in range(0, len(q), 20000):
        s = q[i:i + 20000]; g = [f4(w(B["p"][s, j])) for j in (T[0], T[1], ax)]; ow = np.ascontiguousarray(h[s], "i4"); ho = f4(hw[s]); t = np.zeros((len(s), 5, NR), "f4")
        lib.env(ctypes.c_int64(len(s)), *map(ptr, g), ptr(ow), ptr(ho), D(250.), D(np.log(AB / HB)), D(9.4 * HB / AB), D(ZW), nc, ptr(st), *map(ptr, H), len(LGM), NLIGHT, ND, D(LD0), D(DLD), NR, *map(ptr, K), ptr(t)); out[i:i + 20000] = t
        if i % 100000 == 0: print(ax, part, i, len(q), f"{time.time()-T0:.0f} s", flush=True)
    np.savez(os.path.join(W, f"env_{ax}_{part}.npz"), q=q, out=out)
if __name__ == "__main__": read() if sys.argv[1] == "read" else env(*map(int, sys.argv[2:5]))

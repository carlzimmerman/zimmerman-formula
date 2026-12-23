"""WFI14 step 2: the box with the measured errors on its true star masses. Light: WFI7's lone hosts and their light; speeds and numbers: WFI10's box table; both unedited but for the star masses put in.
python3 -W ignore -B wfi14_box.py light <tag> | box <tag> <desi|fresh> <draw>; tags: chk (Gaussian 0.082, the box's own), LOW, MID, HIGH, LOWG (Gaussian, equal rms), LOWN (N for B), FLOW, FMID, FHIGH (Wisconsin's error, for the fresh sky). -> WFI14_STORE/sim_<tag>.npz, <tag>/box_*.npz (outside git)
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); S14 = os.environ["WFI14_STORE"]
for q in ("WFI7_equal_mass_by_light", "WFI10_one_halo_for_all"): sys.path.insert(0, os.path.join(C22, q))
import numpy as np
SC = ((9.6, 10.706, 11.034, 11.421, 12.212, 13.), (9.55, 10.6, 10.9, 11.2, 11.7, 12.2))
CM = (.105, .123)      # shared part from the core alone, red and blue: 0.109 and 0.128 less the weighing's own 0.030 and 0.036 (wfi14_masses_real.out; amendment A2)
def shapes(tag):
    """[red or blue, class] -> core, wide, share of wide"""
    g = lambda s: np.tile([s, s, 0.], (2, 3, 1)); rms = lambda e: np.sqrt((1 - e[..., 2]) * e[..., 0] ** 2 + e[..., 2] * e[..., 1] ** 2)
    if tag == "chk": return g(.082)
    if tag.startswith("G"): return g(float(tag[1:]))
    Z = np.load(os.path.join(S14, "shapes.npz")); e = Z["B" if tag.startswith("F") else "A2" if tag == "LOWN" else "A"].copy()
    if "HIGH" in tag: e[..., :2] = np.sqrt(e[..., :2] ** 2 + Z["c"][:, None, None] ** 2)
    if "MID" in tag: e[..., :2] = np.sqrt(e[..., :2] ** 2 + np.array(CM)[:, None, None] ** 2)
    if tag == "LOWG": r = rms(e); e = np.stack([r, r, 0 * r], -1)
    return e
def err(D, quiet, tag, r):
    e = shapes(tag)[(~quiet).astype(int), np.clip(np.searchsorted((10.9, 11.2), D, "right"), 0, 2)]; return np.where(r.random(len(D)) < e[:, 2], e[:, 1], e[:, 0]) * r.standard_normal(len(D))
def scale(tag):
    """true simulated star mass -> true mass on DESI's scale, such that true mass plus error has DESI's own number per volume (amendment A2)"""
    p = os.path.join(S14, f"scale_{tag}.npz")
    if not os.path.exists(p):
        T = np.load(os.path.join(S14, "true4.npy"))[:, 0]; g = np.load(os.path.join(HERE, "..", "..", "_external_data", "wfi4", "um.npy"), mmap_mode="r"); quiet = np.log10(np.maximum(g["obs_sfr"], 1e-6)) - np.log10(g["obs_sm"]) < -11; q = np.load(os.path.join(HERE, "..", "..", "_external_data", "wfi4", "density.npz")); t, n = q["t"], q["n"] * (250 / .7) ** 3; ok = n > 3; t, n = t[ok], n[ok]; G = np.arange(9., 13.01, .02); h = np.interp(G, *SC) + np.minimum(G - 9.6, 0) + np.maximum(G - 13, 0); r = np.random.default_rng(5); u = [(r.random(len(T)), r.standard_normal(len(T))) for _ in range(3)]
        for it in range(12):
            D = np.interp(T, G, h); e = shapes(tag)[(~quiet).astype(int), np.clip(np.searchsorted((10.9, 11.2), D, "right"), 0, 2)]; x = np.sort(np.concatenate([D + np.where(a < e[:, 2], e[:, 1], e[:, 0]) * b for a, b in u]))[::-1]; y = np.interp(n * 3, np.arange(1, len(x) + 1), x); d = t - y; h = h + .7 * np.interp(h, t, d); h = np.maximum.accumulate(h + 1e-7 * np.arange(len(h)))
        print(f"{tag}: slope of DESI's scale against the simulation's at 10.75, 11.05, 11.45: " + " ".join(f"{np.interp(1., (0, 1), (0, (np.interp(np.interp(m, h, G) + .1, G, h) - np.interp(np.interp(m, h, G) - .1, G, h)) / .2)):.2f}" for m in (10.75, 11.05, 11.45)) + f"; largest number misfit left {np.abs(d[(t > 10.) & (t < 11.7)]).max():.3f} dex", flush=True); np.savez(p, G=G, h=h)
    Z = np.load(p); return lambda T: np.interp(T, Z["G"], Z["h"])
def noisy(T, quiet, tag, seed):
    """star masses with errors. The measured errors are in dex of DESI's scale, so they are put on there (amendment A2); chk: the box's own 0.082 dex on the box's own scale"""
    r = np.random.default_rng(900 + seed)
    if tag == "chk": return T + .082 * r.standard_normal(len(T))
    if tag.endswith("+blue"): t = tag[:-5]; D = scale(t)(T); return D + err(D, quiet, t, r) + .17 * ~quiet          # post hoc row: DESI's masses of blue galaxies too high by 0.17 dex, as the weighed masses say
    D = scale(tag)(T); return D + err(D, quiet, tag, r)
def light(tag, seed=1):
    import wfi7_sim as S; from wfi7_lib import EB, NC, MEAS, RM; t0 = time.time(); g, h = S.base(); c = S.cat(); T = np.load(os.path.join(S14, "true7.npy")); assert np.array_equal(T[:, 1].astype(int), g["id"] % 100000); quiet = np.log10(np.maximum(g["obs_sfr"], 1e-6)) - np.log10(g["obs_sm"]) < -11; x = noisy(T[:, 0], quiet, tag, seed); a = np.sort(x)[::-1]; sc = S.scales(c, a, 2720.); Pos, Vel = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); cen = g["upid"] == -1; K = {k: S.kernel(k) for k in (2.6, None)}
    th = S.cKDTree(h[:, :3] % S.BOX, boxsize=S.BOX); idc = np.flatnonzero(cen); ix = dict(zip(g["id"][idc].tolist(), idc.tolist())); par = np.array([ix.get(u, -1) for u in g["upid"].tolist()]); par[cen] = idc; up = np.where(par >= 0, par, np.arange(len(x))); hid = th.query(Pos[up] % S.BOX)[1]; print(f"{tag}: ready, {time.time() - t0:.0f} s", flush=True)
    cache = {}                                             # light of the surroundings of hosts met before; it does not depend on the star mass
    W7 = os.environ["WFI7_STORE"]; F = [np.load(p) for p in [os.path.join(W7, f"sim_{n}.npz") for n in ("2720", "2720_0.1", "2720_0.2", "2720_0.3")] + [os.path.join(S14, f) for f in sorted(os.listdir(S14)) if f.startswith("sim_") and f.endswith(".npz")]]
    for ax in range(3): ids = np.concatenate([f[f"{i}{ax}_id"] for f in F for i in range(NC)]); u, j = np.unique(ids, return_index=True); cache[ax] = (u, {q: np.concatenate([f[f"{i}{ax}_{q}"][1:] for f in F for i in range(NC)], 1)[:, j] for q in "BN"})
    del F; R = {}; rng = np.random.default_rng(7)
    for i in range(NC):
        lm = S.remap(x, sc[i])
        for ax in range(3):
            D = [S.loners(Pos, Vel, lm, i, ax, rng.random(len(x)) < MEAS) for _ in range(S.NDR)]; H = np.unique(np.concatenate(D)); mult = sum(np.isin(H, d).astype(int) for d in D); ms_ = 10 ** lm[H]; sat = ~cen[H] & (par[H] >= 0); key = f"{i}{ax}"; u, far = cache[ax]; w = np.minimum(np.searchsorted(u, H), len(u) - 1); has = u[w] == H; new = np.flatnonzero(~has); m, r = g["m"][H].astype(float) / .7, g["r"][H].astype(float) * S.SA / .7
            for nm, k in K.items():
                q = "B" if nm else "N"; own = k(np.maximum(m - ms_, .5 * m), r, k.conc(m, r, g["v"][H].astype(float)), np.zeros(len(H))) + ms_[:, None] / np.pi / RM ** 2 / 1e6; o = np.empty((3, len(H), len(RM)), "f4"); o[0] = own; o[1:, has] = far[q][:, w[has]]
                if len(new): o[1:, new] = np.stack(S.light(k, g, h, H[new], ax, ms_[new], sat[new], hid[H[new]])[1:])
                R[f"{key}_{q}"] = o
            R.update({key + "_mult": mult, key + "_lm": lm[H], key + "_sat": ~cen[H], key + "_M": g["m"][H] / .7, key + "_ss": np.log10(np.maximum(g["obs_sfr"][H], 1e-6)) - x[H], key + "_xyz": Pos[H], key + "_id": H}); print(f"{tag} class {i} axis {ax}: lone hosts per draw {np.mean([len(d) for d in D]):.0f}, new ones {len(new)}, mean log halo mass {np.log10(np.average(m, weights=mult)):.2f}; {time.time() - t0:.0f} s", flush=True)
    np.savez(os.path.join(S14, f"part_{tag}_{seed}.npz"), **R); os.replace(os.path.join(S14, f"part_{tag}_{seed}.npz"), os.path.join(S14, f"sim_{tag}{'' if seed == 1 else f'_{seed}'}.npz"))
def box(tag, nm, draw):
    d = os.path.join(S14, tag); os.makedirs(d, exist_ok=True); W10 = os.environ["WFI10_STORE"]
    for f in ("orph.npy",):
        if not os.path.exists(os.path.join(d, f)): os.link(os.path.join(W10, f), os.path.join(d, f))
    os.environ["WFI10_STORE"] = d; import wfi10_box as B, wfi4_lib as L4; t0 = time.time(); np.seterr(all="ignore"); g = L4.simcat().copy(); T = np.load(os.path.join(S14, "true4.npy")); assert np.array_equal(T[:, 1].astype(int), g["id"] % 100000); quiet = np.log10(np.maximum(g["obs_sfr"], 1e-6)) - np.log10(g["obs_sm"]) < -11; g["obs_sm"] = g["obs_sm"] if tag == "own" else 10 ** noisy(T[:, 0], quiet, tag, 10 * draw + (nm == "fresh")); L4.simcat = lambda: g; B.boxtable(nm, 0., draw, False); print(tag, nm, draw, f"{time.time() - t0:.0f} s", flush=True)
if __name__ == "__main__": a = sys.argv[1:]; light(a[1], int(a[2]) if len(a) > 2 else 1) if a[0] == "light" else box(a[1], a[2], int(a[3]))

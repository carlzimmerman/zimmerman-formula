"""WFI7, post hoc (written after the KiDS reading): the same comparison without the lone rule. Is the shortfall of light against the simulated halos special to lone galaxies?
Sky: every galaxy of the three classes with a measured redshift on KiDS-Legacy north, weighted by one over its chance of one. Simulation: every galaxy of the class, satellites in their hosts. And the two samples of Heydenreich et al. 2025 by number per volume (ranked by star mass, not by light).
python3 -W ignore -B wfi7_all.py sim -> STORE/all_sim.npz; ... grade -> wfi7_all.out"""
from wfi7_sim import *
ZL = ((.1, .2, -19.5), (.2, .3, -20.5)); NS = 7000
if sys.argv[1] == "sim":
    g, h = base(); c = cat(); from astropy.io import fits; mr = np.array(fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data["ABS_MAG_R"], float); x = np.log10(g["obs_sm"].astype(float)); a = np.sort(x)[::-1]; sc = scales(c, a, AREA); Pos = g["pos"][:, :3].astype(float); cen = g["upid"] == -1; K = kernel(2.6)
    th = cKDTree(h[:, :3] % BOX, boxsize=BOX); idc = np.flatnonzero(cen); ix = dict(zip(g["id"][idc].tolist(), idc.tolist())); par = np.array([ix.get(u, -1) for u in g["upid"].tolist()]); par[cen] = np.flatnonzero(cen); up = np.where(par >= 0, par, np.arange(len(x))); hid = th.query(Pos[up] % BOX)[1]; R = {}; rng = np.random.default_rng(17); lms = [remap(x, sc[i]) for i in range(NC)]
    sets = [np.flatnonzero((lms[i] >= EB[i]) & (lms[i] < EB[i + 1])) for i in range(NC)]
    for z0, z1, cut in ZL: V = (DC(z1) ** 3 - DC(z0) ** 3) * AREA / 41252.96 * 4 * np.pi / 3; n = ((c["z"] > z0) & (c["z"] < z1) & (mr < cut)).sum() / V * (BOX / .7) ** 3; sets.append(np.argsort(-x)[:int(n)]); print(z0, "number per volume", n / (BOX / .7) ** 3, "log star mass above", x[sets[-1]].min(), flush=True)
    for s, S in enumerate(sets):
        lm = lms[s] if s < NC else x; y = []
        for ax in range(3): H = rng.choice(S, min(NS, len(S)), False); sat = ~cen[H] & (par[H] >= 0); y.append((np.stack(light(K, g, h, H, ax, 10 ** lm[H], sat, hid[H])), lm[H], ~cen[H]))
        R[f"{s}_T"] = np.concatenate([q[0] for q in y], 1); R[f"{s}_lm"] = np.concatenate([q[1] for q in y]); R[f"{s}_sat"] = np.concatenate([q[2] for q in y]); print(s, "satellites", R[f"{s}_sat"].mean(), "signal", ring(R[f"{s}_T"].sum(0).mean(0)).round(1), flush=True)
    np.savez(os.path.join(STORE, "all_sim.npz"), **R)
if sys.argv[1] == "grade":
    from wfi7_shear import lib, kids, run, patches, NP; from wfi7_lens import chance; from astropy.io import fits; OUT = []
    def P_(s): print(s, flush=True); OUT.append(s)
    R = np.load(os.path.join(STORE, "all_sim.npz")); c = cat(); mr = np.array(fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data["ABS_MAG_R"], float); S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; i, j = np.floor((c["ra"] - 120) / .1).astype(int), np.floor((c["de"] + 7) / .1).astype(int); on = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); on[on] = H[i[on], j[on]]; L, G = lib(), kids(); V = np.load(os.path.join(EXT, "lvm1", "light.npz")); PB = os.path.join(os.path.dirname(REPO), "_external_data", "desi_dr1_lensing", "extracted", "ggl"); P_("light bending over the simulation's, 60 to 300 kpc and 300 kpc to 1 Mpc; no random points taken off; errors from 20 patches"); rr = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
    for s, nm in enumerate(("all galaxies, light class", "all galaxies, middle class", "all galaxies, heavy class", "z 0.1 to 0.2, M_r below -19.5", "z 0.2 to 0.3, M_r below -20.5")):
        A = np.flatnonzero(on & ((klass(c["z"], c["lm"]) == s) if s < NC else (c["z"] > ZL[s - 3][0]) & (c["z"] < ZL[s - 3][1]) & (mr < ZL[s - 3][2]))); O = run(L, G, c["ra"][A], c["de"][A], c["z"][A]); cc = np.interp(c["z"][A], V["GR"], V["cal"]); q, pt = patches(c["ra"][A]); ms = (c["fl"][A] == 0) | (c["fl"][A] == -1); T_, lm_ = R[f"{s}_T"].sum(0), R[f"{s}_lm"]
        for lab, w in (("all targets", np.ones(len(A))), ("measured redshifts", ms / np.clip(chance(c, A), .2, 1))):
            v = np.ones(len(lm_))
            if s < NC: b = np.arange(EB[s], EB[s + 1] + .01, .05); hs, hm = np.histogram(c["lm"][A], b, weights=w * O[:, 2, :IN].sum(1))[0], np.histogram(lm_, b)[0]; v = (hs / np.maximum(hm, 1))[np.clip(np.digitize(lm_, b) - 1, 0, len(hs) - 1)]
            T = ring((v[:, None] * T_).sum(0) / v.sum()); y = lambda m: ((w * m * cc) @ O[:, 0]) / ((w * m) @ O[:, 2]); e2 = ((w * cc) ** 2 @ O[:, 1] ** 2) / (w @ O[:, 2]) ** 2
            def am(Y, k): u = np.zeros(NR); u[k] = 1 / e2[k]; return (u * Y * T).sum() / (u * T * T).sum()
            o = []
            for k in (slice(0, IN), slice(IN, NR)): J = np.array([am(y((pt != p).astype(float)), k) for p in range(NP)]); o.append(f"{am(y(np.ones(len(A))), k):.3f} +- {np.sqrt((NP - 1) / NP * ((J - J.mean()) ** 2).sum()):.3f}")
            P_(f"{nm}, {lab} ({int((w > 0).sum()):,}; simulated satellites {R[f'{s}_sat'].mean():.2f}): {o[0]}; outside {o[1]}"); P_("   sky       " + " ".join(f"{x:6.1f}" for x in y(np.ones(len(A))))); P_("   simulated " + " ".join(f"{x:6.1f}" for x in T))
        if s >= NC:
            zm = np.mean(c["z"][A])
            for sv in ("KiDS", "DES", "HSCY3"): d = fits.open(os.path.join(PB, sv, f"deltasigma_BGS_BRIGHT_zmin_{ZL[s - 3][0]}_zmax_{ZL[s - 3][1]}_blindA_boost_False.fits"))[1].data; x = d["rp"] * 1e3 / .7 / (1 + zm); k = (x > 90) & (x < 950); f = .7 * (1 + zm) ** 2; t = np.exp(np.interp(np.log(x[k]), np.log(rr), np.log(T))); a, b = d["ds"][k] * f, d["ds_err"][k] * f; P_(f"   published {sv} over simulated at " + " ".join(f"{v:.0f}" for v in x[k]) + " kpc: " + " ".join(f"{v:.2f}" for v in a / t) + f"; together {(a * t / b ** 2).sum() / (t * t / b ** 2).sum():.3f} +- {(t * t / b ** 2).sum() ** -.5:.3f}")
    open(os.path.join(HERE, "wfi7_all.out"), "w").write("\n".join(OUT) + "\n")

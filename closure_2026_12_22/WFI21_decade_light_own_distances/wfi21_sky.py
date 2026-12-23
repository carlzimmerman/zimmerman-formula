"""WFI21 step 1 and 2: python3 -W ignore -B wfi21_sky.py build | lens | shear <part> <parts> | put. No mode prints a tangential signal.
build: all blocks -> sorted source tables and the mask; lens: WFI7's lens step as it stands, then which lenses lie on sky WFI7 could not use; shear: sums per distance bin round every lens and 60 random points; put: parts together, WFI7's repair (A2) and the joined sums for every choice of distances"""
from wfi21_lib import *
if __name__ == "__main__":
    mode = sys.argv[1]; T0 = time.time(); SG = float(open(os.path.join(STORE, "sign.txt")).read())
    if mode == "build":
        x, nf = sources(SG); M, F, D0, A = N.sky(x); np.savez(os.path.join(STORE, "mask.npz"), M=M, F=F, D0=D0, A=A); b = np.searchsorted((ZM[1:] + ZM[:-1]) / 2, x[5]); m = []; print(nf, "blocks", x.shape[1], "shapes", round(A), "square degrees", round(time.time() - T0), "s", flush=True)
        for q in range(4): G = SH.grid(x[:, b == q]); np.save(os.path.join(STORE, f"grid{q}.npy"), G[0]); np.save(os.path.join(STORE, f"grid{q}_i.npy"), G[1]); m.append([int(G[2]), int(G[3]), float(G[4]), float(G[5])]); print("bin", q + 1, G[0].shape[1], round(time.time() - T0), "s", flush=True)
        json.dump(m, open(os.path.join(STORE, "grid.json"), "w")); x[2:] = 0; np.save(os.path.join(STORE, "nshape.npy"), np.array([nf, x.shape[1]]))
    if mode == "lens":
        M, F, D0, A = mask(); nf, ns = np.load(os.path.join(STORE, "nshape.npy")); sys.argv = ["wfi7_new.py", "lens"]; load("wfi7_new.py", sources=lambda *a, **k: (np.zeros((6, ns)), nf), sky=lambda x: (M, F, D0, A)); p = os.path.join(STORE, "lens_new.npz"); Z = dict(np.load(p)); O = os.path.join(STORE, "mask_old.npz")
        if os.path.exists(O): V = np.load(O); Z["unread"] = ~N.on(V["M"], float(V["D0"]), Z["ra"], Z["de"])
        np.savez(p, **Z); u = Z["unread"]; s = "on sky WFI7 could not use (new part), by class: " + " ".join(f"{(u & (Z['kl'] == i)).sum():,} of {(Z['kl'] == i).sum():,}" for i in range(NC)) + f"; together {u.sum():,} of {len(u):,}; in the south {(Z['ra'] >= 285).sum():,}"; print(s); open(os.path.join(WORK, "wfi7_new_lens.out"), "a").write(s + "\n")
    if mode == "shear":
        p, n = int(sys.argv[2]), int(sys.argv[3]); Z = np.load(os.path.join(STORE, "lens_new.npz")); ra, de, z = Z["ra"], Z["de"], Z["z"]; k = np.arange(p, len(z), n); LB = SH.ctypes.CDLL(os.path.join(STORE, "wfi7_loop.so")); G = grids(); M, F, D0, A = mask(); q, _ = SH.patches(ra); q[0], q[-1] = N.R0 - 1, N.R0 + 361; pt = np.clip(np.searchsorted(q, ra, "right") - 1, 0, N.NP - 1)
        O = N.allbins(LB, G, ra[k], de[k], z[k]); print(p, "lenses", round(time.time() - T0), "s", flush=True); R = np.zeros(1) if OLDWAY else N.nback(LB, G, q, pt[k], z[k], N.points(F, D0, np.random.default_rng(11), 6000000), np.random.default_rng([14, p])); np.savez(os.path.join(STORE, f"part_{p}_{n}.npz"), O=O, R=R, k=k, q=q, pt=pt); print(p, "done", round(time.time() - T0), "s", flush=True)
    if mode == "plant":
        import wfi7_grade; Z = np.load(os.path.join(STORE, "lens_new.npz")); LB = SH.ctypes.CDLL(os.path.join(STORE, "wfi7_loop.so")); ra = Z["ra"]; np.savez(os.path.join(STORE, "plant_new.npz"), P=join(N.allbins(LB, grids(), ra, Z["de"], Z["z"], SH.planted(Z)), Z["z"], ra)[:, 5]); print("planted", round(time.time() - T0), "s")
    if mode == "put":
        n = int(sys.argv[2]); Z, K, KL = [np.load(os.path.join(STORE, q + ".npz")) for q in ("lens_new", "sums_kids", "lens_kids")]; z, kl, ra = Z["z"], Z["kl"], Z["ra"]; OUT = []; O = R = None
        for p in range(n):
            f = np.load(os.path.join(STORE, f"part_{p}_{n}.npz"))
            if O is None: O, R = np.zeros((4, len(z)) + f["O"].shape[2:]), np.zeros((2, 4, len(z)) + f["O"].shape[2:]); q, pt = f["q"], f["pt"]
            O[:, f["k"]] = f["O"]; R[:, :, f["k"]] = f["R"]
        np.savez(os.path.join(STORE, "bins_new.npz"), O=O, R=R); g = kl * 2 + Z["red"]; H = N.hidden(O, R, z, kl); HK = [K["O2"][KL["kl"] == i, 2].sum(0) / (K["R2"][:, KL["kl"] == i, 2].sum((0, 1)) / N.NRD) for i in range(NC)]; O2, E = N.repair(O, R, z, g, H); OK = O.copy()
        for i in range(NC): k = np.flatnonzero(kl == i); OK[:, k] = N.repair(O[:, k], R[:, :, k], z[k], g[k], HK[i])[0]
        OUT.append("H, share of far sources left round light galaxies: " + " ".join(f"{v:.3f}" for v in H)); OUT += [f"{('light', 'middle', 'heavy')[u // 2]:6s} {('blue', 'red')[u % 2]:4s} bin {b + 1}: factor " + " ".join(f"{v:.3f}" for v in e) for (u, b), e in E.items()]; out = dict(q=q, pt=pt)
        for tag, S, kw in (("2", O2, {}), ("3", O2, dict(dz=.3)), ("b", O2, dict(borrowed=True)), ("f", O2, dict(bins=(2, 3))), ("e", O2, dict(bins=(0, 1))), ("n", O, {}), ("k", OK, {}), ("u", O2, dict(sh=1.)), ("d", O2, dict(sh=-1.)), ("s", O2, dict(sh=-2.)), ("fu", O2, dict(bins=(2, 3), sh=1.)), ("fd", O2, dict(bins=(2, 3), sh=-1.)), ("eu", O2, dict(bins=(0, 1), sh=1.)), ("ed", O2, dict(bins=(0, 1), sh=-1.))): out["O" + tag] = join(S, z, ra, **kw); out["R" + tag] = np.array([join(R[i], z, ra, **kw) for i in (0, 1)])
        np.savez(os.path.join(STORE, "sums_new.npz"), **out); np.savez(os.path.join(STORE, "fixed_new.npz"), O2=O2); open(os.path.join(H21, "wfi21_repair.out"), "w").write("\n".join(OUT) + "\n"); print("\n".join(OUT[:1]), round(time.time() - T0), "s")

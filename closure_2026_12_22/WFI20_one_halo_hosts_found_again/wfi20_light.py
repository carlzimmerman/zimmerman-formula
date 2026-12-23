"""WFI20 step 2: the light bent by simulated lone hosts when hosts are raised in star mass by u and the lone ones are found again. WFI7's simulation, rule and halo light, used as they are.
python3 -W ignore -B wfi20_light.py hosts | far <axis> <B|N> <part 0..> <parts> | put [part parts]. hosts: lone hosts for every raise and way; far: light of the surroundings of hosts not met before; put: one file per raise, in WFI7's form.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, time; sys.dont_write_bytecode = True; H20 = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(H20); sys.path.insert(0, os.path.join(C22, "WFI7_equal_mass_by_light")); import wfi7_sim as S; from wfi7_lib import *; import pickle
E20, W7, W14 = os.environ["WFI20_STORE"], os.environ["WFI7_STORE"], os.environ["WFI14_STORE"]; UPS = (-.20, -.10, 0., .10, .20, .30, .42, .55); SETS = [(0., "A", u) for u in UPS] + [(0., "C", u) for u in UPS if u > 0] + [(.1, "A", u) for u in UPS]; name = lambda n, w, u: f"{w}{n}_{u:+.2f}"
def thin(lm, u, r): e = np.arange(9., 12.6, .1); a, b = np.histogram(lm, e)[0], np.histogram(lm + u, e)[0]; c = (e[1:] + e[:-1]) / 2; k = b > 30; return r.random(len(lm)) < np.interp(lm + u, c[k], np.minimum(a[k] / b[k], 1.))
def loners(P, V, lh, lj, i, ax, ms):
    """wfi7_sim.loners with one star mass for the host's role and one for the neighbour's"""
    o = [y for y in range(3) if y != ax]; X = P[:, o] % S.BOX; s = (P[:, ax] + V[:, ax] / S.VH) % S.BOX; H = np.flatnonzero(ms & (lh >= EB[i]) & (lh < EB[i + 1])); N = np.flatnonzero(lj > EB[i] - ISO - .001); T = cKDTree(X[N], boxsize=S.BOX); ok = np.ones(len(H), bool)
    for a in range(0, len(H), 4000):
        nb = T.query_ball_point(X[H[a:a + 4000]], 1000. / S.KP, workers=2); m = np.array([len(x) for x in nb]); I = np.repeat(np.arange(a, a + len(m)), m); J = N[np.concatenate([np.array(x, int) for x in nb])]; h = H[I]; dl = s[J] - s[h]; dl -= S.BOX * np.round(dl / S.BOX); d = lj[J] - lh[h]; k = (J != h) & (np.abs(dl * S.VH) < WV); ok[I[k & ms[J] & (d > -ISO)]] = False
        q = k & ~ms[J] & (d > 0); dx = X[J[q]] - X[h[q]]; dx -= S.BOX * np.round(dx / S.BOX); ok[I[q][(dx ** 2).sum(1) < (300 / S.KP) ** 2]] = False
    return H[ok]
def setup():
    g, h = S.base(); cen = g["upid"] == -1; th = cKDTree(h[:, :3] % S.BOX, boxsize=S.BOX); idc = np.flatnonzero(cen); ix = dict(zip(g["id"][idc].tolist(), idc.tolist())); par = np.array([ix.get(u, -1) for u in g["upid"].tolist()]); par[cen] = idc; up = np.where(par >= 0, par, np.arange(len(cen))); hid = th.query(g["pos"][up][:, :3].astype(float) % S.BOX)[1]; return g, h, cen, ~cen & (par >= 0), hid
def hosts():
    g, h = S.base(); c = S.cat(); Pos, Vel = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); x0 = np.log10(g["obs_sm"].astype(float)); out = {}; t0 = time.time()
    for n in (0., .1):
        x = x0 + n * np.random.default_rng(70).standard_normal(len(x0)) if n else x0; sc = S.scales(c, np.sort(x)[::-1], 2720.); r = np.random.default_rng(7); M = {(i, ax): [r.random(len(x)) < MEAS for _ in range(S.NDR)] for i in range(NC) for ax in range(3)}
        for i in range(NC):
            lm = S.remap(x, sc[i]); lm = np.where(lm < 0, sc[i][1][0] + x - sc[i][0][0], lm)                          # below the matched range one to one, for hosts and neighbours that are raised
            for n_, w, u in SETS:
                if n_ != n: continue
                lh = lm + u; lj = lm if w == "A" else np.where(thin(lm, u, np.random.default_rng([20, i])), lm + u, -9.)
                for ax in range(3): D = [loners(Pos, Vel, lh, lj, i, ax, m) for m in M[i, ax]]; H = np.unique(np.concatenate(D)); out[name(n, w, u), i, ax] = (H, sum(np.isin(H, d).astype(int) for d in D), lh[H])
                print(name(n, w, u), "class", i, "lone hosts per draw", int(np.mean([len(d) for d in D])), f"{time.time() - t0:.0f} s", flush=True)
    pickle.dump(out, open(os.path.join(E20, "hosts.pkl"), "wb"), 4)
def known(ax, q):
    """surroundings already worked out by WFI7 and WFI14 for the same galaxies"""
    F = [os.path.join(W7, f"sim_{n}.npz") for n in ("2720", "2720_0.1", "2720_0.2", "2720_0.3")] + [os.path.join(W14, f"sim_{n}.npz") for n in ("LOW", "MID", "HIGH", "chk")]; I, V = [], []
    for p in F:
        Z = np.load(p)
        for i in range(NC): I.append(Z[f"{i}{ax}_id"]); V.append(Z[f"{i}{ax}_{q}"][1:])
    I, j = np.unique(np.concatenate(I), return_index=True); return I, np.concatenate(V, 1)[:, j]
def far(ax, q, part, parts):
    t0 = time.time(); O = pickle.load(open(os.path.join(E20, "hosts.pkl"), "rb")); need = np.unique(np.concatenate([v[0] for k, v in O.items() if k[2] == ax])); I, _ = known(ax, q); new = np.setdiff1d(need, I)[part::parts]; print(f"axis {ax} {q}: needed {len(need)}, new in this part {len(new)}", flush=True); g, h, cen, sat, hid = setup(); K = S.kernel(2.6 if q == "B" else None); L = []
    for a in range(0, len(new), 3000): H = new[a:a + 3000]; L.append(np.stack(S.light(K, g, h, H, ax, np.zeros(len(H)), sat[H], hid[H])[1:]).astype("f4")); print(f"axis {ax} {q} part {part}: {a + len(H)} of {len(new)}, {time.time() - t0:.0f} s", flush=True)
    np.savez(os.path.join(E20, f"far_{ax}_{q}_{part}.npz"), id=new, v=np.concatenate(L, 1))
def put(part=0, parts=1):
    O = pickle.load(open(os.path.join(E20, "hosts.pkl"), "rb")); g, h, cen, sat, hid = setup(); K = dict(B=S.kernel(2.6), N=S.kernel(None)); FA = {}
    for ax in range(3):
        for q in "BN": I, V = known(ax, q); z = [np.load(os.path.join(E20, f)) for f in sorted(os.listdir(E20)) if f.startswith(f"far_{ax}_{q}_") and f.endswith(".npz")]; I = np.concatenate([I] + [x["id"] for x in z]); V = np.concatenate([V] + [x["v"] for x in z], 1); o = np.argsort(I); FA[ax, q] = (I[o], V[:, o])
    for n, w, u in SETS[int(part)::int(parts)]:
        R = {}
        for i in range(NC):
            for ax in range(3):
                H, mult, lh = O[name(n, w, u), i, ax]; ms_ = 10 ** lh; m, r = g["m"][H].astype(float) / .7, g["r"][H].astype(float) * S.SA / .7; key = f"{i}{ax}_"
                for q in "BN": I, V = FA[ax, q]; j = np.searchsorted(I, H); assert np.array_equal(I[j], H); own = K[q](np.maximum(m - ms_, .5 * m), r, K[q].conc(m, r, g["v"][H].astype(float)), np.zeros(len(H))) + ms_[:, None] / np.pi / RM ** 2 / 1e6; R[key + q] = np.concatenate([own[None], V[:, j]]).astype("f4")
                R.update({key + "mult": mult, key + "lm": lh, key + "sat": ~cen[H], key + "M": g["m"][H] / .7, key + "ss": np.zeros(len(H)), key + "xyz": g["pos"][H][:, :3], key + "id": H})
        np.savez(os.path.join(E20, f"sim_{name(n, w, u)}.npz"), **R); print("put", name(n, w, u), flush=True)
if __name__ == "__main__": a = sys.argv[1:]; dict(hosts=hosts, put=put, far=lambda *z: far(int(z[0]), z[1], int(z[2]), int(z[3])))[a[0]](*a[1:])

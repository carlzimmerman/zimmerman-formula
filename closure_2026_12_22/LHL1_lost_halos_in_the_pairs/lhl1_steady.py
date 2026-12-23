"""LHL1 addendum A1, the steady crowd: how fast must galaxies move to keep their own crowd in place in a halo (Jeans' equation, summed over halos), and which t does that ask for? After the fact, no vote.
  python3 -W ignore -B lhl1_steady.py   -> lhl1_steady.out, .json
Written as sums over the galaxies, so no curve through the counts is needed: N s_r^2 (x) = x^(2 - 2b) [ sum over galaxies beyond x of w A x_k^(2b - 3) + the outer value ], A = V_c^2 / V_200^2 at the galaxy, x = r / r200c.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from lhl1_simba import *; import lhl1_simba as Z
def simba_vr(S):
    """square of the radial speed over the halo's own speed squared, for simba()'s satellites in their order"""
    import h5py; f = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); g, hd, at = f["galaxy_data"], f["halo_data/dicts"], f["simulation_attributes"].attrs; a, bx = float(at["scale_factor"]), float(at["boxsize"]); H = 68 * float(at["E_z"]) / 1e3; ms, pos, vel, p, cen = g["dicts/masses.stellar"][:], g["pos"][:], g["vel"][:], g["parent_halo_index"][:], g["central"][:].astype(bool); al = np.load(EXT + "/lhl1/um_cen.npz")["all_"]; o = np.argsort(-ms); lm = np.zeros(len(ms)); lm[o] = np.interp(np.arange(1, len(ms) + 1) * (UBOX / UH) ** 3 / (bx / 1e3) ** 3, np.arange(1, len(al) + 1), al, right=0.)
    c = np.full(len(hd["masses.total"]), -1); q = np.flatnonzero(cen & (p >= 0)); c[p[q]] = q; h = np.where(p >= 0, c[np.maximum(p, 0)], -1); i = np.flatnonzero(~cen & (h >= 0) & (lm >= 9.95)); i = i[lm[h[i]] >= 10.6]; h = h[i]; D = pos[i] - pos[h]; D -= bx * np.round(D / bx); D *= a; r = np.sqrt((D ** 2).sum(1)); v = vel[i] - vel[h] + H * D; vq = lambda n: hd["virial_quantities." + n][:][p[h]]; M2, R2 = vq("m200c"), vq("r200c") * a; ok = (M2 > 0) & (vq("m2500c") > 0)
    V2 = (G * M2 / R2)[ok]; vv = (v ** 2).sum(1)[ok] / 3 / V2; assert np.allclose(vv, S["vv"], rtol=1e-6); return ((v * D).sum(1) / r)[ok] ** 2 / V2
def crowd(x, A, vv, w, b):
    """mean of v^2/3 in the four bins (halo's own speed squared = 1) that keeps the crowd in place; anisotropy b"""
    o = (x >= .85) & (x < 1.); N1 = w[o].sum() / .15; s1 = (w[o] * vv[o]).sum() / w[o].sum() / (1 - 2 * b / 3); i = x < 1.; W = w[i] * A[i] * x[i] ** (2 * b - 3); xi = x[i]; e = 3 - 2 * b; I = lambda lo, hi: np.maximum(hi ** e - lo ** e, 0) / e; out = []
    for lo, hi in zip(XB[:-1], XB[1:]): k = (x >= lo) & (x < hi); out.append(((W * I(lo, np.minimum(hi, xi)) * (xi > lo)).sum() + N1 * s1 * I(lo, hi)) / w[k].sum() * (1 - 2 * b / 3))
    return np.array(out)
def sel(T, c): k = (T["d"] > 40) & (T["x"] < 1.2); return k & (T["ls"] >= 10.6) & (np.abs(T["ls"] - T["lh"]) <= .5) if c == "P" else k
def means(T, k, key, w): b = np.digitize(T["x"][k], XB) - 1; g = (b >= 0) & (b < NB); return np.bincount(b[g], (w * T[key][k])[g], NB) / np.bincount(b[g], w[g], NB)
if __name__ == "__main__":
    U = um(); r_ = 10 ** U["lM"] * U["xv"] / (U["M2"] * U["x"]); U["w2"] = U["vv"] * r_; U["A"] = U["w2"] / U["u2"]; S, _, _ = simba(); S["w2"] = S["vv"]; S["A"] = S["vv"] / S["u2"]; vr = simba_vr(S); ru = rooms(U["P"], 3, UBOX); out = {}
    R1 = json.load(open(HERE + "/lhl1_simba_real.json")); R2 = json.load(open(HERE + "/lhl1_sky_real.json"))
    for c in ("P", "A"):
        ks = sel(S, c); kb = cls(S, c); bb = np.digitize(S["x"][kb], XB) - 1; be = lambda k: 1 - (3 * S["w2"][k] - vr[k]).sum() / (2 * vr[k].sum()); idx = np.flatnonzero(kb); b0 = be(kb); P(f"class {c}: Simba's orbits, beta {b0:.2f}, by bin " + f2([be(idx[bb == i]) for i in range(NB)], 2))
        sj = crowd(S["x"][ks], S["A"][ks], S["w2"][ks], np.ones(ks.sum()), b0); sm = means(S, ks, "w2", np.ones(ks.sum())); miss = .5 * np.log(sm / sj); am = np.sqrt(means(S, ks, "A", np.ones(ks.sum()))); P("   check on Simba's own satellites: speed over V_c, equation " + f2(np.sqrt(sj) / am) + ", measured " + f2(np.sqrt(sm) / am) + ", measured over equation " + f2(np.exp(miss))); ck(np.abs(miss).max() < .07, f"class {c}: the equation gives Simba's own speeds to 7 per cent in every bin (worst {100 * np.abs(miss).max():.0f})")
        e = berr(S, kb)
        for q in QS:
            ku = sel(U, c); kc = cls(U, c); U2 = dict(U, u2=U["w2"]); wq = np.where(U["orp"], QS[q](U["d"]), 1.)
            def tj(b, room=None, add=0.):
                k = ku if room is None else ku & (ru != room); y = .5 * np.log(crowd(U["x"][k], U["A"][k], U["w2"][k], wq[k], b)); return fit(y + add, model(U2, kc, q, None if room is None else (ru != room).astype(float)), e), y
            (t, K, x2), y = tj(b0); J = np.array([tj(b0, r)[0][0] for r in range(27)]); eR = math.sqrt(26 / 27 * ((J - J.mean()) ** 2).sum()); lo, hi = tj(0.)[0][0], tj(.4)[0][0]; tm = tj(b0, None, miss)[0][0]; er = math.sqrt(eR ** 2 + ((hi - lo) / 4) ** 2 + (tm - t) ** 2); a = np.sqrt(means(U, ku, "A", wq[ku])); m = model(U2, kc, q); g = lambda x: np.exp(m[:, int(np.argmin(np.abs(TG - x)))]) / a
            out[f"{c}|{q}"] = dict(t=float(t), err=er, eR=eR, b0=float(lo), b4=float(hi), with_miss=float(tm)); P(f"   q {q}: t {t:.2f} +- {er:.2f} (rooms {eR:.2f}; beta 0 and 0.4: {lo:.2f}, {hi:.2f}; with Simba's miss taken over: {tm:.2f}); common factor {math.exp(K):.3f}; speed over V_c, equation " + f2(np.exp(y) / a) + "; UM at t 0, 1: " + f2(g(0.)) + " | " + f2(g(1.)))
        j = out[f"{c}|main"]; P(f"   class {c}, q main, against source S {(j['t'] - R1[c + '|main']['t']) / math.hypot(j['err'], R1[c + '|main']['err']):+.1f} joint errors, against source C {(j['t'] - R2['desi|main']['t']) / math.hypot(j['err'], R2['desi|main']['err']):+.1f}")
    json.dump(out, open(HERE + "/lhl1_steady.json", "w"), indent=0); P("LHL1 addendum A1, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL"); open(HERE + "/lhl1_steady.out", "w").write("\n".join(LG) + "\n")

"""SAC1, before the rules: how much more star mass per unit of red light do older stars mean AT ONE COLOUR? No crowding is used or printed here.
k = d log10(star mass / r light) / d Dn4000 at fixed g - r, for galaxies with the discs' own spread of colour and Dn4000.
Way 1: 60,000 made-up star histories on E-MILES BaSTI models (IMF 'bi 1.30', near Kroupa). Way 2: DESI FastSpecFit star masses. -> sac1_k.out, sac1_k.json"""
import json; from sac1_lib import *; from astropy.io import fits; OUT = []
def say(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
BAND = dict(g=(3990, 5480), r=(5680, 7160), z=(8500, 9950), w1=(31000, 37500)); WIN = dict(b4=(3850, 3950), r4=(4000, 4100), hb=(4041.6, 4081.5), hc=(4083.5, 4122.25), hr=(4128.5, 4161.0)); TAU = np.linspace(0, 3, 16); ZS = [-.96, -.66, -.35, -.25, .06, .15, .26, .40]
def grid():
    f = os.path.join(PUB, "ssp.npz")
    if os.path.exists(f): q = np.load(f); return q["ages"], q["T"], q["M"], list(q["keys"])
    m = [l.split() for l in open(os.path.join(EXT, "lam9_emiles_bi_basti", "out_mass_BI_BASTI")) if l.split()[:2] == ["BI", "1.30"]]; mz = np.array([[float(l[2]), float(l[3]), float(l[5])] for l in m]); ages = np.unique(mz[:, 1]); keys = list(BAND) + list(WIN); T = np.zeros((len(ZS), len(ages), len(TAU), len(keys))); M = np.zeros((len(ZS), len(ages)))
    lam = 1680.2 + .9 * np.arange(53689); use = ((lam > 3500) & (lam < 10000)) | ((lam > 30900) & (lam < 37600)); l = lam[use]
    for i, z in enumerate(ZS):
        uz = np.unique(mz[:, 0]); zz = uz[np.argmin(abs(uz - z))]
        for j, a in enumerate(ages):
            s = fits.getdata(os.path.join(PUB, "ssp", f"Ebi1.30Z{'m' if z < 0 else 'p'}{abs(z):.2f}T{a:07.4f}_iTp0.00_baseFe.fits"))[use]; M[i, j] = mz[(mz[:, 0] == zz) & (mz[:, 1] == a), 2][0]
            for t, tau in enumerate(TAU):
                q = s * np.exp(-tau * (l / 5500.) ** -.7)
                for n, k in enumerate(keys): lo, hi = {**BAND, **WIN}[k]; w = (l >= lo) & (l < hi); T[i, j, t, n] = np.sum(q[w] * l[w]) / np.sum(1 / l[w]) if k in BAND else (np.mean(q[w] * l[w] ** 2) if k in ("b4", "r4") else np.mean(q[w]))
    np.savez(f, ages=ages, T=T, M=M, keys=keys); return ages, T, M, keys
def models(n=60000, seed=1, zlo=-.9, zhi=.35, quench=.4, burst=.3, taumax=1.5):
    ages, T, M, keys = grid(); rng = np.random.default_rng(seed); ed = np.r_[0, np.sqrt(ages[1:] * ages[:-1]), 14.]; sub = np.linspace(0, 1, 9)[1:] - 1 / 16; A = ed[:-1, None] + np.diff(ed)[:, None] * sub; dA = np.diff(ed) / 8
    t0, tau = rng.uniform(6, 13.5, n), 10 ** rng.uniform(np.log10(.7), np.log10(30), n); tq, fq = 10 ** rng.uniform(-1.3, .6, n), rng.uniform(0, 1, n); fq[rng.random(n) > quench] = 1; ab, fb = rng.uniform(.05, 2, n), 10 ** rng.uniform(-2.5, -.5, n); fb[rng.random(n) > burst] = 0; met, tv = rng.uniform(zlo, zhi, n), rng.uniform(0, taumax, n); W = np.zeros((n, len(ages)))
    for i in range(0, n, 5000):
        s = slice(i, i + 5000); x = t0[s, None, None] - A[None]; q = np.where(x > 0, x * np.exp(-np.maximum(x, 0) / tau[s, None, None]), 0) * np.where(A[None] < tq[s, None, None], fq[s, None, None], 1); W[s] = q.sum(2) * dA
    W /= W.sum(1, keepdims=True); W *= 1 - fb[:, None]; W[np.arange(n), np.argmin(abs(ages[None] - ab[:, None]), 1)] += fb
    iz = np.clip(np.searchsorted(ZS, met) - 1, 0, len(ZS) - 2); wz = np.clip((met - np.array(ZS)[iz]) / np.diff(ZS)[iz], 0, 1); it = np.clip((tv / TAU[1]).astype(int), 0, len(TAU) - 2); wt = tv / TAU[1] - it; S = 0; mass = 0
    for a, wa in ((0, 1 - wz), (1, wz)):
        mass = mass + wa * (W * M[iz + a]).sum(1)
        for b, wb in ((0, 1 - wt), (1, wt)): S = S + (wa * wb)[:, None] * np.einsum("ij,ijk->ik", W, T[iz + a, :, it + b, :])
    v = dict(zip(keys, S.T)); cont = v["hb"] + (v["hr"] - v["hb"]) * (4102.9 - 4061.5) / (4144.75 - 4061.5); return dict(gr=-2.5 * np.log10(v["g"] / v["r"]), rz=-2.5 * np.log10(v["r"] / v["z"]), rw=-2.5 * np.log10(v["r"] / v["w1"]), met=met, tv=tv, age=(W * ages).sum(1), fq=fq, fb=fb, dn=v["r4"] / v["b4"], hd=38.75 * (1 - v["hc"] / cont), ml=np.log10(mass / v["r"]), mlz=np.log10(mass / v["z"]))
def like(gr, dn, Gr, Dn, bins=(np.arange(-.02, 1.121, .04), np.arange(.95, 2.15, .05))):
    """weights that give a parent sample the discs' own spread in colour and Dn4000"""
    H, h = np.histogram2d(Gr, Dn, bins)[0], np.histogram2d(gr, dn, bins)[0]; i, j = np.digitize(gr, bins[0]) - 1, np.digitize(dn, bins[1]) - 1; ok = (i >= 0) & (j >= 0) & (i < H.shape[0]) & (j < H.shape[1]); w = np.zeros(len(gr)); w[ok] = np.where(h > 9, H / np.maximum(h, 1), 0)[i[ok], j[ok]]; return w, float(H[h > 9].sum() / len(Gr))
def fit(v, gr, cols, w, more=()):
    X = np.stack([np.ones(len(gr)), gr, gr ** 2, gr ** 3, *more, *cols], 1); s = np.sqrt(w); k = w > 0; b = np.linalg.lstsq(X[k] * s[k, None], v[k] * s[k], rcond=None)[0]; r = v[k] - X[k] @ b; return b[-len(cols):], float(np.sqrt(np.average(r ** 2, weights=w[k])))
if __name__ == "__main__":
    t = pd.concat([q.m for q in discs()[0]], ignore_index=True); d = t[t.spec & t.phot]; say(f"discs in the five sets {len(t)}; with a good spectrum {len(d)}; by set", dict(d.tag.value_counts())); say(f"g - r middle {d.gr.median():.2f} spread {d.gr.std():.2f}; Dn4000 middle {d.dn.median():.2f} spread {d.dn.std():.2f}, listed error {d.edn.median():.3f}")
    X = np.stack([np.ones(len(d)), d.gr, d.gr ** 2, d.gr ** 3], 1); say(f"Dn4000 left over at one colour: spread {np.std(d.dn - X @ np.linalg.lstsq(X, d.dn, rcond=None)[0]):.3f}"); res = {}
    for lab, kw in (("main", {}), ("no quench, no burst", dict(quench=0, burst=0)), ("all quenched in part", dict(quench=1.)), ("bursts in all", dict(burst=1.)), ("poor in metals", dict(zhi=-.2)), ("rich in metals", dict(zlo=-.3)), ("little dust", dict(taumax=.5)), ("much dust", dict(taumax=3.))):
        m = models(**kw); w, cov = like(m["gr"], m["dn"], d.gr, d.dn); k, s = fit(m["ml"], m["gr"], [m["dn"]], w); kz, _ = fit(m["mlz"], m["gr"], [m["dn"]], w); k2, s2 = fit(m["ml"], m["gr"], [m["dn"], m["hd"]], w); c = np.average(np.gradient(np.polyval(np.polyfit(m["gr"], m["ml"], 3, w=np.sqrt(w)), np.array([.35, .65])), .3)); res[lab] = dict(k=k[0], kz=kz[0], k2=list(k2), spread=s, cover=cov); say(f"models, {lab:22s} k = {k[0]:+.3f} (z light {kz[0]:+.3f}); with H-delta too: Dn {k2[0]:+.3f}, per A of H-delta {k2[1]:+.4f}; colour slope {c:.2f}; spread left {s:.3f} dex; covers {cov:.2f} of the discs")
    F = np.concatenate([np.load(f)[["Z", "ZWARN", "SPECTYPE", "FLUX_G", "FLUX_R", "FLUX_Z", "LOGMSTAR", "LOGMSTAR_IVAR", "DN4000", "DN4000_IVAR", "DN4000_MODEL", "APERCORR"]] for f in sorted(glob.glob(os.path.join(EXT, "fjd1_fastspec", "*.npy")))]); q = (F["Z"] > .005) & (F["Z"] < .1) & (F["FLUX_G"] > 0) & (F["FLUX_R"] > 0) & (F["LOGMSTAR"] > 8.5) & (F["DN4000_IVAR"] > 400) & (F["DN4000"] > .8) & (F["DN4000"] < 2.5); F = F[q]; gr = -2.5 * np.log10(F["FLUX_G"] / F["FLUX_R"]).astype(float); z = F["Z"].astype(float); ml = F["LOGMSTAR"] - np.log10(F["FLUX_R"]) - 2 * np.log10(z * (1 + z / 2))
    for lab, dn in (("measured Dn4000", F["DN4000"]), ("Dn4000 of its own model", F["DN4000_MODEL"])):
        for zmax in (.05, .1):
            u = z < zmax; w, cov = like(gr[u], dn[u].astype(float), d.gr, d.dn); k, s = fit(ml[u], gr[u], [dn[u].astype(float)], w, [z[u], z[u] ** 2]); w2 = w * (abs(ml[u] - np.median(ml[u])) < 1); k, s = fit(ml[u], gr[u], [dn[u].astype(float)], w2, [z[u], z[u] ** 2]); res[f"DESI {lab} z<{zmax}"] = dict(k=float(k[0]), spread=s, n=int((w2 > 0).sum())); say(f"DESI star masses, {lab}, z < {zmax}: k = {k[0]:+.3f}; spread left {s:.3f} dex; {(w2 > 0).sum()} galaxies; covers {cov:.2f}")
    json.dump(res, open(os.path.join(HERE, "sac1_k.json"), "w"), indent=1); open(os.path.join(HERE, "sac1_k.out"), "w").write("\n".join(OUT) + "\nNo crowding used. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")

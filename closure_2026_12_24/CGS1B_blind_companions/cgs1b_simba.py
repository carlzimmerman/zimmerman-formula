#!/usr/bin/env python3
"""CGS1B: is the reading line of the page right (read = 0.91 true + 0.012)? Simba's galaxies seen along three axes, same cuts, same fit; then models planted on the members of each host's own halo, strangers left as they are.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import numpy as np, h5py, cgs1b_lib as L, cgs1b_forecast as F
from scipy.spatial import cKDTree
P = os.path.join(L.REPO, "_external_data", "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"); CA = os.path.join(L.OUT, "simba.npz")
def load():
    if not os.path.exists(CA):
        with h5py.File(P, "r") as f: g, d, h = f["galaxy_data"], f["galaxy_data/dicts"], f["halo_data"]; np.savez(CA, pos=g["pos"][:], vel=g["vel"][:], ms=d["masses.stellar"][:], hi=d["masses.HI"][:], hid=g["parent_halo_index"][:], cen=g["central"][:], m200=h["dicts/virial_quantities.m200c"][:])
    return dict(np.load(CA))
def sky(S, ax, lgmin=9.2, comp=8.7, seprand=None):
    a = .8389; box = 147058.8 * a; Hz = 68 * 1.09915 / 1000; pos = S["pos"] * a; o = [j for j in range(3) if j != ax]; ms = np.log10(np.maximum(S["ms"], 1)); lg = np.log10(np.maximum(S["hi"], 1)) + np.log10(1.33); mb = np.log10(S["ms"] + 1.33 * S["hi"]); los = pos[:, ax] * Hz + S["vel"][:, ax]; Lv = box * Hz
    H = np.flatnonzero((lg > lgmin) & (mb >= 9.7) & (mb < 11.3)); t = cKDTree(np.mod(pos[:, o], box), boxsize=box * 1.0000001); nb = t.query_ball_point(np.mod(pos[H][:, o], box), 500.); I, J = np.repeat(np.arange(len(H)), [len(v) for v in nb]), np.concatenate([np.array(v, int) for v in nb]); k = H[I] != J; I, J = I[k], J[k]; d = pos[J][:, o] - pos[H[I]][:, o]; d -= box * np.round(d / box); R = np.hypot(*d.T); dv = los[J] - los[H[I]]; dv -= Lv * np.round(dv / Lv); w = np.abs(dv) < 1000
    lone = np.ones(len(H), bool); lone[I[w & (ms[J] > mb[H[I]] - .5)]] = False; k = lone[I] & w & (R > 30) & (R < 300) & (ms[J] > comp); new = np.cumsum(lone) - 1; h = dict(msS=ms[H][lone], lgas=lg[H][lone], mb=mb[H][lone], hid=S["hid"][H][lone], cen=S["cen"][H][lone]); return h, dict(h=new[I[k]], R=R[k], dv=dv[k], same=S["hid"][J[k]] == h["hid"][new[I[k]]])
if __name__ == "__main__":
    out = []; say = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a)))); LG0, CP0, XC0 = [float(v) for v in (sys.argv[1:4] or (9.2, 8.7, 1.3))]; tag = "" if len(sys.argv) < 4 else "_" + "_".join(sys.argv[1:4]); say("least gas", LG0, "least companion star mass", CP0, "largest |x|", XC0); S = load(); rng = np.random.default_rng(5); say("galaxies", len(S["ms"])); K = []
    for ax in range(3): K.append(sky(S, ax, LG0, CP0))
    n0 = np.cumsum([0] + [len(k[0]["mb"]) for k in K]); h = {q: np.concatenate([k[0][q] for k in K]) for q in K[0][0]}; c = {q: np.concatenate([k[1][q] + (n0[j] if q == "h" else 0) for j, k in enumerate(K)]) for q in K[0][1]}
    r = h["lgas"] - h["msS"]; k = np.ones(len(r), bool); p = np.polyfit(h["mb"], r, 2)
    for _ in range(6): d = r - np.polyval(p, h["mb"]); k = np.abs(d - np.median(d)) < 1.; p = np.polyfit(h["mb"][k], r[k] , 2)
    h["x"] = r - np.polyval(p, h["mb"]); ok = np.abs(h["x"]) < XC0; keep = ok[c["h"]]; c = {q: v[keep] for q, v in c.items()}; i = c["h"]; R = c["R"]
    say(f"three skies: lone hosts {int(ok.sum())} (central {h['cen'][ok].mean():.3f}), companions {len(i)}, of the host's own halo {c['same'].mean():.3f}; spread of x among hosts of companions {h['x'][i].std():.3f}, middle {np.median(h['x'][i]):.3f}; own-halo share by x " + ", ".join(f"{c['same'][(h['x'][i] > a) & (h['x'][i] <= b)].mean():.3f}" for a, b in ((-1.3, -.15), (-.15, .15), (.15, 1.3))))
    f = "canonical"; e = rng.normal(size=len(i)) * 25; lm2 = np.log10(np.maximum(S["m200"][h["hid"]], 1e10)); s0 = np.log10(L.law_s(h["mb"][i], R, f)); inn = lambda y: L.inner(h, i, R, y); own = inn(s0)
    # Simba's own halos: true slope from M200c of the host's halo
    true = inn(np.log10(L.halo_s(h["mb"][i], lm2[i], R))); g = L.setup(h, c, f, dv=c["dv"] + e); q = g.run(); er = np.sqrt(g.hess(q)[g.nb, g.nb]); say(f"Simba's own speeds: true {true:+.4f} (from halo masses), read {q[g.nb] + own:+.4f} +- {er:.4f}; by the page's line {.91 * true + .012:+.4f}"); fs = 1 / (1 + np.exp(-q[g.nb + 1:])); say(f"   floor share {fs[g.c].mean():.3f}; not of the own halo {1 - c['same'].mean():.3f}")
    X = {"law": s0, "bary": np.log10(np.sqrt(F.model_s2("bary", h["msS"][i], h["lgas"][i], R, f)))}
    for m in ("lensing", "moster", "behroozi"): X[m] = np.log10(np.sqrt(F.model_s2(m, h["msS"][i], h["lgas"][i], R, f)))
    for t_ in (-.12, -.06, .06): X[f"law x 10^({t_:+.2f} x)"] = s0 + t_ * h["x"][i]
    A, B = [], []
    for m, y in X.items():
        b = []
        for k in range(12): dv = np.where(c["same"], rng.normal(size=len(i)) * 10 ** y, c["dv"]) + rng.normal(size=len(i)) * 25; dv = np.where(np.abs(dv) < 1000, dv, 0); b.append(L.setup(h, c, f, dv=dv).like(g).run()[g.nb] + own)
        A.append(inn(y)); B.append(np.mean(b)); say(f"   planted {m:22s} true {A[-1]:+.4f} read {B[-1]:+.4f} +- {np.std(b) / 12 ** .5:.4f}")
    z = np.polyfit(A, B, 1); say(f"reading line, mine: read = {z[0]:.3f} x true {z[1]:+.4f}, left over {np.std(np.array(B) - np.polyval(z, A)):.4f}; page's 0.91, +0.012")
    json.dump(dict(line=z.tolist(), own=[true, float(q[g.nb] + own), float(er)]), open(os.path.join(L.HERE, f"cgs1b_simba{tag}.json"), "w")); open(os.path.join(L.HERE, f"cgs1b_simba{tag}.out"), "w").write("\n".join(out) + "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")

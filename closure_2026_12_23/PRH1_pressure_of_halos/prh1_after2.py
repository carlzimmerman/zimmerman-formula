"""PRH1, AFTER the reading, no vote. (1) S0 read at the sky's own swing (prh1_after.py): the simulated universe whose hosts sit as far from their companions' median speed as the sky's do. (2) Only hosts with 5 or more companions that sit still among them (swing below half their spread), and the rest, alike on the sky and in the boxes.
python3 -B -W ignore prh1_after2.py -> prh1_after2.out"""
import json; from prh1_fit import *; from prh1_forecast import skyneff; from concurrent.futures import ProcessPoolExecutor; NE = skyneff()
def hosts(D, a):
    u = (D["c"][D["I"]] == a) & (D["R"] < RC[a]) & (np.abs(D["vs"]) < 1500) & (D["wz"][D["I"]] > 0); I, v = D["I"][u], D["vs"][u]; o = np.argsort(I, kind="stable"); I, v = I[o], v[o]; q, st, n = np.unique(I, return_index=True, return_counts=True); k = n >= 5; z = np.array([(lambda x: abs(np.median(x)) / max(1.4826 * np.median(np.abs(x - np.median(x))), 60.))(v[s:s + m]) for s, m in zip(st[k], n[k])]); return q[k], z, n[k]
def load(kind, nm, noise):
    if kind == "sky": D = skyset(nm); d = np.load(W + "/hosts_sky.npz"); D["vs"] = d["V"][(~d["hid"])[d["I"]]].astype(float); return D
    D = boxset(nm, np.load(W + "/share.npy"), noise); d = np.load(os.path.join(W, f"box_{nm}_{noise}_1.6.npz")); D["vs"] = np.concatenate([d[f"V{ax}"][d[f"lc{ax}"] > LIM[q]] for ax in range(3) for q in range(5)]).astype(float); return D
def job(a):
    kind, nm, noise = a; D = load(*a); o = {}
    for c in (2, 3):
        q, z, n = hosts(D, c); w = D["wz"][q] * n; m = (w * z).sum() / w.sum(); g = np.random.default_rng(1); bt = [(lambda i: (w[i] * z[i]).sum() / w[i].sum())(g.integers(0, len(z), len(z))) for _ in range(200)]; o[f"{c}swing"] = (float(m), float(np.std(bt)), float((D["wz"][q] * n).sum() / D["wz"][q].sum()))
        for t, k in (("still", z < .5), ("moving", z >= .5)):
            s = np.zeros(len(D["c"]), bool); s[q[k]] = True; r = reduce(D, c, sel=s); e = np.sqrt(r["L"].sum(0)[5]) / r["L"].sum(0)[2] if kind == "sky" else np.array(NE[c]["e"])
            try: b = jack(r) if kind == "sky" else solve(r, None, MAIN, e=e)
            except Exception as x: o[f"{c}{t}"] = None; continue
            o[f"{c}{t}"] = (float(b["lnS"]), float(b.get("err", 0)), int(k.sum()), float(b["c"]), float(np.log10(b["M"])))
        r = reduce(D, c); o[f"{c}all"] = float(solve(r, None, MAIN, e=None if kind == "sky" else np.array(NE[c]["e"]))["lnS"])
    return a, o
if __name__ == "__main__":
    NO = (.12, .2, .3, .4); J = [("sky", "both", 0)] + [("box", n, x) for n in ("um", "tng") for x in NO]; L = []; say = lambda s: (P(s), L.append(s))
    with ProcessPoolExecutor(4) as e: R = dict(e.map(job, J))
    K = R[J[0]]; ER = {2: .111, 3: .146}
    for c in (2, 3):
        m, s, nn = K[f"{c}swing"]; say(f"class {EB[c]} to {EB[c + 1]}: sky swing {m:.3f} +- {s:.3f} (companions per system {nn:.1f}); S sky {np.exp(K[f'{c}all']):.3f}")
        for n in ("um", "tng"):
            x = np.array([R[("box", n, q)][f"{c}swing"][0] for q in NO]); y = np.array([R[("box", n, q)][f"{c}all"] for q in NO]); f = np.polyfit(x, y, 1); s0 = np.interp(m, x, y) if m < x.max() else np.polyval(f, m); sl = f[0] * s; say(f"   {n}: swing at noise .12 .2 .3 .4 {np.round(x, 3).tolist()} (companions {np.round([R[('box', n, q)][f'{c}swing'][2] for q in NO], 1).tolist()}), S0 {np.round(np.exp(y), 2).tolist()} -> at the sky's swing S0 {np.exp(s0):.2f}{'' if m < x.max() else ' (drawn on beyond the box)'}, S' {np.exp(K[f'{c}all'] - s0):.3f}, error of ln S' from chance {ER[c]} and from the swing {sl:.3f}")
        for t in ("still", "moving"):
            q = K[f"{c}{t}"]; say(f"   {t}: sky {q[2]} systems, light c {q[3]:.1f}, log M {q[4]:.2f}, S {np.exp(q[0]):.3f}, error of ln S {q[1]:.2f} | " + " | ".join(f"{n} S0 " + " ".join(f"{np.exp(R[('box', n, x)][f'{c}{t}'][0]):.2f}" for x in NO) for n in ("um", "tng")))
    open(HERE + "/prh1_after2.out", "w").write("\n".join(L) + "\n")

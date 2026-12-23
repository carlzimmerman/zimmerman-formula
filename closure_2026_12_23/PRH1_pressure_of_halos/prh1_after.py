"""PRH1, AFTER the reading, no vote: is the sky's surplus made by hosts that are not the true centres?
Handle taken from speeds and places alone: for hosts with five or more companions inside RC and 1,500 km/s, how far the host sits from the companions' median speed and mean place, in units of their own spread. Compared with the simulated universes at growing star-mass noise, whose S0 and light shape are known.
python3 -B -W ignore prh1_after.py -> prh1_after.out"""
import json; from prh1_fit import *; from prh1_forecast import skyneff
from concurrent.futures import ProcessPoolExecutor; NE = skyneff()
def swing(D, a, nmin=5):
    u = (D["c"][D["I"]] == a) & (D["R"] < RC[a]) & (np.abs(D["vs"]) < 1500) & (D["wz"][D["I"]] > 0); I, v = D["I"][u], D["vs"][u]; o = np.argsort(I, kind="stable"); I, v = I[o], v[o]; q, st, n = np.unique(I, return_index=True, return_counts=True); k = n >= nmin; r = []
    for s, m, h in zip(st[k], n[k], q[k]): x = v[s:s + m]; md = np.median(x); sp = 1.4826 * np.median(np.abs(x - md)); r.append((md, max(sp, 60.), m, h))
    r = np.array(r); w = D["wz"][r[:, 3].astype(int)] * r[:, 2]; z = np.abs(r[:, 0]) / r[:, 1]; f = lambda t: (w * t).sum() / w.sum(); return len(r), f(z), f(z > 1.), float(f(r[:, 2]))
def job(a):
    kind, nm, noise = a
    if kind == "sky": D = skyset(nm); d = np.load(W + "/hosts_sky.npz"); ok = ~d["hid"] & (True if nm == "both" else d["kids"] == (nm == "kids")); D["vs"] = d["V"][ok[d["I"]]].astype(float); s0 = None
    else: D = boxset(nm, np.load(W + "/share.npy"), noise); d = np.load(os.path.join(W, f"box_{nm}_{noise}_1.6.npz")); D["vs"] = np.concatenate([d[f"V{ax}"][d[f"lc{ax}"] > LIM[q]] for ax in range(3) for q in range(5)]).astype(float)
    o = [f"{nm:7s} noise {noise if noise else 'sky':>4}"]
    for c in (1, 2, 3):
        n, z, f, m = swing(D, c, 4 if c == 1 else 5); r = reduce(D, c); b = solve(r, None, MAIN, e=np.array(NE[c]["e"]) if kind == "box" else None); o.append(f"class {EB[c]}: systems {n:5d}, median swing {z:.3f}, beyond one spread {f:.3f} | light c {b['c']:.1f}, log M {np.log10(b['M']):.2f}, S {np.exp(b['lnS']):.3f}")
    return "\n     ".join(o)
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as e: T = list(e.map(job, [("sky", "both", 0), ("sky", "kids", 0), ("sky", "decade", 0)] + [("box", n, x) for n in ("um", "tng") for x in (.12, .2, .3, .4)]))
    P("\n".join(T)); open(HERE + "/prh1_after.out", "w").write("\n".join(T) + "\n")

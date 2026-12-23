"""WFI16 known answers, before the sky is read. python3 -W ignore -B wfi16_checks.py prep | made | power | box | parts
prep: counts, cross shear and noise of the lenses, the box drawn and stored; made: (a); power: (b); box: (c) with every row; parts: (c) with only some of the box's companions. kappa = 1/2, 5.41 and L* are FITTED; adopts nothing."""
from wfi16_lib import *; import pickle, time, json
np.seterr(all="ignore"); T0 = time.time(); OUT = []; NM = ("light", "middle", "heavy")
def say(s): print(s, f"[{time.time() - T0:.0f} s]", flush=True); OUT.append(s)
f3 = lambda x, d=3: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); ST = lambda n: os.path.join(OUTD, n)
ROWS = {"main": {}, "beta -0.25": dict(beta=-.25), "beta +0.25": dict(beta=.25), "spread 0.2 dex": dict(s=.2), "spread 0.5 dex": dict(s=.5), "floor shaped as at 500 to 1000 kpc": dict(floor="far"), "speeds within 1000 km/s": dict(W=1000), "power-law halo": dict(halo="power"), "light to 1 Mpc": dict(rings=slice(0, 11)), "light without 60 to 95 kpc": dict(rings=slice(2, 7)), "number profile a power law": dict(nu="power"), "stars 1.4 times heavier": dict(star=1.4), "spread read off the speeds": dict(s=None), "concentration by light alone": dict(cw="plain"), "beta -0.5": dict(beta=-.5), "beta +0.5": dict(beta=.5)}
def load(): B = pickle.load(open(ST("box1.pkl"), "rb")); Q = np.load(ST("prep.npz")); return B, Q["va"], Q["vp"], Q["np"], Q["w"] if "w" in Q else None
def cls(D, c, cut=None): return np.flatnonzero((D["cl"] == c) & (True if cut is None else cut))
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "prep":
        D, _ = skydata(); W = np.bincount(cell(D), D["W"], 90); va, vp, npr = [], [], []
        for c in range(3):
            k = cls(D, c); lw = (D["num"] - D["b"])[k]; x = D["O"][k, 1] * D["c"][k, None]; va.append(((x * lw[:, None]) ** 2).sum(0) / (lw @ D["O"][k, 2]) ** 2); vp.append((x ** 2).sum(0) / D["O"][k, 2].sum(0) ** 2); w = D["W"][D["I"]][(D["R"] < 300) & (D["cl"][D["I"]] == c)]; npr.append(w.sum() ** 2 / (w ** 2).sum()); z = one(D, k, comp=1, nb=200); say(f"{NM[c]}: lenses {len(k):,} (KiDS {np.sum(D['sky'][k] == 0):,}), red {D['red'][k].mean():.2f}, median z {np.median(D['z'][k]):.3f}; companions 30 to 300 kpc {len(w):,}, counted by weight {npr[-1]:.0f}; chance share {(D['b'][k] * D['W'][k]).sum() / (D['num'][k] * D['W'][k]).sum():.2f}; (d) cross shear in place of the tangential, in units of a halo of log mass 12.8: {z['al'][0]:+.2f} +- {spread(z['al'], z['nj']):.2f} -> {'PASS' if abs(z['al'][0]) < 3 * spread(z['al'], z['nj']) else 'FAIL'}; noise by ring, Msun/pc^2: {f3(va[-1] ** .5, 1)}; every lens once {f3(vp[-1] ** .5, 1)}")
        np.savez(ST("prep.npz"), va=va, vp=vp, np=npr, W=W); B = boxdata(1, W); pickle.dump(B, open(ST("box1.pkl"), "wb"), 4); say(f"box: lone hosts, counted once per shell and line of sight {B['n']:,}, companions {np.sum(B['R'] < 300):,}; share of WFI10's lone hosts for which WFI7 stored the light {B['frac'].mean():.2f}")
    if mode in ("made", "power"):
        B, va, vp, NP_, _ = load(); nus = [boxone(B, cls(B, c), va[c], vp[c], dict(cw="own"))["nu"] for c in range(3)]; say("number profiles handed to the made companions (inner slope, outer slope, bend in kpc): " + "; ".join(f3(n, 2) for n in nus))
    if mode == "made":
        F = []
        for seed in (1, 2, 3):
            M = made(B, seed, nus); z = [boxone(M, cls(M, c), va[c], vp[c], trial=(0, NP_[c])) for c in range(3)]; F.append([q["F"][0] for q in z]); say(f"set {seed}: planted 1, F {f3(F[-1])}; concentration error {f3([q['shape'] for q in z])}")
        m = np.mean(F, 0); say(f"(a) mean of three sets {f3(m)} -> {'PASS' if np.abs(m - 1).max() < .05 else 'FAIL'}")
        for r in ("spread 0.2 dex", "spread 0.5 dex", "spread read off the speeds"): say(f"   {r}: " + f3([boxone(M, cls(M, c), va[c], vp[c], ROWS[r], trial=(0, NP_[c]))["F"][0] for c in range(3)]))
    if mode == "power":
        M = made(B, 1, nus); N = 200; res = {}
        for sl in (1., .7):
            z = [boxone(M, cls(M, c), va[c], vp[c], slip=sl, trial=(N, NP_[c]), seed=3 + c) for c in range(3)]
            if sl == 1.: w = np.array([z_["own"] ** 2 + z_["shape"] ** 2 for z_ in z]) ** -1; w /= w.sum(); say(f"noise on F by class {f3([q['own'] for q in z])}, from concentration {f3([q['shape'] for q in z])}; weights of the classes, fixed from here on {f3(w)}"); Q = dict(np.load(ST("prep.npz"))); np.savez(ST("prep.npz"), **dict(Q, w=w))
            f = w @ np.array([q["F"] for q in z]); sh = w @ np.array([q["shape"] for q in z]); res[sl] = f; say(f"(b) light times {sl}: F without noise {f[0]:.3f} (by class {f3([q['F'][0] for q in z])}); with the sky's noise {f[1:].mean():.3f} +- {f[1:].std():.3f}, concentration {sh:.3f}")
        e = math.hypot(res[1.][1:].std(), sh); say(f"(b) ratio without noise {res[.7][0] / res[1.][0]:.3f} -> {'PASS' if abs(res[.7][0] / res[1.][0] - .7) < .035 else 'FAIL'}; noise and concentration together {e:.3f}: F below 1 by 3 of them in {np.mean(res[.7][1:] < 1 - 3 * e):.2f} of the tries with 0.7, in {np.mean(res[1.][1:] < 1 - 3 * e):.3f} with 1; smallest slip seen at 3 of them: {3 * e:.2f}")
    if mode == "box":
        B, va, vp, NP_, w = load(); J = {}
        for r, o in ROWS.items():
            z = [boxone(B, cls(B, c), va[c], vp[c], o, nb=0, trial=(0, NP_[c])) for c in range(3)]; f, ow, sh, _ = join(z, w); J[r] = dict(F=[q["F"][0] for q in z], own=[q["own"] for q in z], shape=[q["shape"] for q in z], s=[q["s"][0] for q in z], f=f, fo=ow, fs=sh); say(f"(c) box, {r}: S {1 / f:.3f} (F {f:.3f} +- {ow:.3f}, concentration {sh:.3f}); S by class {f3([1 / q['F'][0] for q in z], 2)}; F by class {f3([q['F'][0] for q in z])} +- {f3([q['own'] for q in z])}" + (f"; spread {f3([q['s'][0] for q in z], 2)} dex" if o.get('s', 0) is None else "") + (f"; floors, light to heavy " + " | ".join(f3(q['floor'], 2) for q in z) + "; km/s by ring " + " | ".join(f3(np.sqrt(q['s2'] * np.exp(q['av'][0])), 0) for q in z) if r == "main" else ""))
        json.dump(J, open(os.path.join(ME, "wfi16_box.json"), "w"), indent=0, default=float)
    if mode == "parts":
        B, va, vp, NP_, w = load(); inside = B["same"]; rv = B["Rv"][B["I"]]; near = B["r3"] < 1.5 * rv
        for lab, p in (("true satellites inside their host's halo only", inside), ("the same without orphans", inside & ~B["orph"]), ("without orphans", ~B["orph"]), ("without orphans among true satellites", ~(B["orph"] & inside)), ("within 1.5 virial radii in space", near), ("everything beyond that only", ~near)):
            try: z = [boxone(B, cls(B, c, B["cen"]), va[c], vp[c], pairs=p, trial=(0, NP_[c])) for c in range(3)]
            except ValueError as e: say(f"{lab}: {e}"); continue
            say(f"(c) box, hosts that are centrals, companions {lab}: S by class {f3([1 / q['F'][0] for q in z], 2)}, joined {1 / (w @ [q['F'][0] for q in z]):.2f}; light by class over all companions' {f3([q['Y'][:7].mean() for q in z], 1)}; floor in the outer ring {f3([q['floor'][-1] for q in z], 2)}; share of the companions kept {p[B['R'] < 300].mean():.2f}")
    open(os.path.join(ME, f"wfi16_checks_{mode}.out"), "w").write("\n".join(OUT) + "\n")

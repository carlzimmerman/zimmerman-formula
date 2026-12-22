#!/usr/bin/env python3
"""LDR2 post hoc, no word: simulated lone red galaxies under the same tightening of "lone" as ldr2_lone.py, sorted by halo mass in the shares and star masses of the real classes. LDR1's simulation step at DESI depth with the limit in star mass changed; an unmeasured neighbour inside 300 kpc counts with 0.1 dex of slack as there. python3 -W ignore -B ldr2_simlone.py sim <axis> <dex> | fit <dex> <sorted|noisy|blind> | join -> tmp/sl_*, ldr2_simlone.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr2_core import *; import ldr1_fair as F1; IS = ("0.5", "0.7", "1.0")
def realset(iso):
    c, p, h = data(); S = pick(c, p, h); n = np.bincount(p["i"][(np.abs(p["dv"]) < 1500) & (-p["dl"] < iso)], minlength=len(p["h"])) > 0; S["ok"] = S["ok"] & ~n & S["red"] & (S["lm"] >= 10.6); u = S["ok"][S["i"]]; S["i"] = S["i"][u]; S["has"] = np.zeros(len(S["ok"]), bool); S["has"][S["i"]] = True; S["sg"] = 10 ** np.nan_to_num(S["S"], nan=0.); return S
if __name__ == "__main__":
    a = sys.argv[1]
    if a == "sim":
        s = open(F1.__file__).read(); s = s[s.index("def sim("):s.index("def run(")]
        for o, n in (("(d > -.5)", "(d > -ISO)"), ("(d <= -.5)", "(d <= -ISO)"), ("(d > -.4)", "(d > -ISO + .1)"), ('os.path.join(TMP, f"fair_{ax}{TAG}.npz")', 'os.path.join(T2, f"sl_{ax}_{ISO}.npz")')): assert s.count(o) == 1, o; s = s.replace(o, n)
        G = dict(vars(F1), ISO=float(sys.argv[3]), T2=T2, TAG=""); exec(s, G); G["sim"](int(sys.argv[2])); sys.exit()
    if a == "join":
        O = []; P = lambda x: (print(x), O.append(x)); P(__doc__.split("python3")[0]); P("canonical; q light / middle / heavy share, companions' km/s; beside it the real classes by central speed")
        for i in IS:
            r = json.load(open(os.path.join(T2, f"lone_canonical_both{i}.json"))); P(f" no neighbour within {i} dex: real      " + " | ".join(f"{r[n]['q']:.2f} ({r[n]['e']:.2f}) {r[n]['kms']:.0f}" for n in CL) + f" | fast over slow {r['fast']['q'] / r['slow']['q']:.2f}")
            for h in ("sorted", "noisy", "blind"): x = json.load(open(os.path.join(T2, f"sl_{i}_{h}.json"))); P(f"                               {h:9s} " + " | ".join(f"{x[n]['q']:.2f} ({x[n]['e']:.2f}) {x[n]['kms']:.0f}" for n in CL) + f" | {x['fast']['q'] / x['slow']['q']:.2f}   halos " + " ".join(f"{x[n]['halo']:.2f}" for n in CL) + "   pairs " + " ".join(str(x[n]["pairs"]) for n in CL))
        open(os.path.join(H2, "ldr2_simlone.out"), "w").write("\n".join(O) + "\n"); sys.exit()
    i, how = sys.argv[2:4]; R = realset(float(i)); LH = lnH(R, "canonical")[0]; cl = classes(R); real = R["has"] & R["ok"]; D = [dict(np.load(os.path.join(T2, f"sl_{x}_{float(i)}.npz"))) for x in range(3)]; off = np.cumsum([0] + [len(d["L"]) for d in D]); S = dict(lm=np.concatenate([d["L"] for d in D]), ok=np.concatenate([d["ok"] & ~d["veto"] for d in D]), mv=np.concatenate([d["mv"] for d in D]), i=np.concatenate([d["i"] + o for d, o in zip(D, off)]), **{k: np.concatenate([d[k] for d in D]).astype(float) for k in ("R", "dv", "dl")}); k = S["ok"][S["i"]]; [S.__setitem__(n, S[n][k]) for n in ("i", "R", "dv", "dl")]; S["has"] = np.zeros(len(S["lm"]), bool); S["has"][S["i"]] = True; S["red"] = np.ones(len(S["lm"]), bool)
    rng = np.random.default_rng(3); key = S["mv"] + {"sorted": 0., "noisy": .3, "blind": 0.}[how] * rng.standard_normal(len(S["mv"])); key = rng.random(len(key)) if how == "blind" else key; lab = np.full(len(S["lm"]), -1); lh = np.zeros(len(S["lm"]), np.float32)
    for lo in np.arange(10.9, 11.79, .1):
        r = real & (R["lm"] >= lo) & (R["lm"] < lo + .1); s = np.flatnonzero(S["has"] & (S["lm"] >= lo) & (S["lm"] < lo + .1)); n = np.array([(r & cl[c]).sum() for c in CL], float)
        if not n.sum(): continue
        e = np.round(np.cumsum(n / n.sum()) * len(s)).astype(int); o = s[np.argsort(key[s], kind="stable")]
        for a, (p, q) in enumerate(zip(np.r_[0, e[:-1]], e)): lab[o[p:q]] = a; m = r & cl[CL[a]]; lh[o[p:q]] = LH[m].mean() if m.any() else LH[r].mean()
    out = {}
    for a, c in enumerate(CL): x = S["has"] & (lab == a); q, r = q_of(S, x, np.repeat(lh[None], 41, 0), "canonical", nb=40); out[c] = dict(q=float(np.exp(q[0])), e=float(q[1:].std()), hosts=r["hosts"], pairs=r["pairs"], kms=float(r["kms"][0]), halo=float(np.median(S["mv"][x])))
    json.dump(out, open(os.path.join(T2, f"sl_{i}_{how}.json"), "w"))

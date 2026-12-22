"""WFI4, post hoc: (1) star masses the law needs below 1.15, blue galaxies; (2) halo and law in one galaxy: the larger of the two, or the law's extra pull added to the halo; (3) raw blue over red by class. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from wfi4_run import *
import wfi4_lib as W
NL = (.4, .6, .8, 1., 1.15, 1.6, 2., 3.)
def lawmode(T, P, foot, N, o, mode):
    k = P["k"]; h = T["I"][k]; ms = 10. ** T["lm"]; r = np.maximum(T["r3"][k], 30.); sm = T["same"]; cs = np.bincount(T["I"][sm], 10. ** T["lmj"][sm], T["n"]); Mh = L.A.nfw(r, T["Mv"][h].astype(float), T["Rv"][h].astype(float), T["Vm"][h]) + ms[h]; Mb = N * ms[h] + cs[h] * np.minimum(r / T["Rv"][h], 1.); Ml = L.A.lawmass(r, Mb, L.A.A0K[foot]); M = dict(law=Ml, larger=np.maximum(Ml, Mh), added=Mh + Ml - Mb)[mode]; dv = np.where(sm[k], T["vh"][k] + T["vr"][k] * np.sqrt(M / Mh) + T["ver"][k], T["dv"][k]); return vb(dv), (np.abs(dv) < 1500).astype(float)
def box(z):
    den, share, seed = z; o = BASE; B, _ = simpairs(den, o, seed); r = np.random.default_rng(1000 + seed); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; col = [[colour(T, P, LINK, share[i], r) for T, P in zip(B, PS[i])] for i in range(3)]; al = [np.ones(T["n"], bool) for T in B]; out = {}
    def put(nm, cs, bw=None): out[nm] = side([[(P, cs[i][a], *(bw[i][a] if bw else (None, None))) for a, P in enumerate(q)] for i, q in enumerate(PS)], 27)
    sets = dict(all=[al] * 3, blue=col, red=[[~x for x in q] for q in col]); [put(k, c) for k, c in sets.items()]
    for ft in L.FT:
        for N in NL: bw = [[lawmode(T, P, ft, N, o, "law") for T, P in zip(B, PS[i])] for i in range(3)]; put(f"law {ft} {N}", col, bw)
        for md in ("larger", "added"): bw = [[lawmode(T, P, ft, 1.15, o, md) for T, P in zip(B, PS[i])] for i in range(3)]; [put(f"{md} {ft} {k}", c, bw) for k, c in sets.items()]
    return out
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); S, den, share = skyside("fresh", BASE)
    with mp.get_context("spawn").Pool(3) as p: B = pool_draws(p.map(box, [(den, share, s) for s in (1, 2, 3)], 1))
    for ft in L.FT:
        c = np.array([2 * mean(S["blue"], B[f"law {ft} {N}"], BC)[0] for N in NL]); e = np.hypot(2 * mean(S["blue"], B[f"law {ft} 1.0"], BC)[1], SYS); g = lambda lv: float(np.exp(np.interp(-lv, -c, np.log(NL)))); say(f"law on {ft}, blue galaxies: star masses needed {g(0):.2f} [{g(e):.2f}, {g(-e):.2f}]; pull on the sky over the law's at 1.0 star masses {np.exp(c[3]):.2f} ({c[3] / e:+.1f} errors, choices included), at 1.15 {np.exp(c[4]):.2f} ({c[4] / e:+.1f})")
        for md, t in (("larger", "in every galaxy the larger of halo and law"), ("added", "the law's extra pull of stars and gas added to the halo")):
            w = []
            for k in ("all", "red", "blue"): m, er = mean(S[k], B[f"{md} {ft} {k}"], BC if k == "blue" else None)[:2]; w.append(f"{k} {np.exp(2 * m):.2f} ({2 * m / np.hypot(2 * er, SYS):+.1f})")
            say(f"   {t}, {ft}: pull on the sky over the forecast, errors with choices: " + ", ".join(w))
    y = 2 * (S["blue"]["y"] - S["red"]["y"]); e = 2 * np.sqrt(jv(S["blue"]["j"] - S["red"]["j"])); say("raw pull of blue over red, near, mid, far; light, middle, heavy: " + " ".join(f"{np.exp(a):.2f}+-{np.exp(a) * b:.2f}" for a, b in zip(y, e)) + "; pairs of blue hosts " + " ".join(f"{x:.0f}" for x in S["blue"]["pairs"]))
    m = [mean(S["all"], B["all"], (i,))[:2] for i in range(3)]; d = 2 * (m[2][0] - m[0][0]); say(f"trend with star mass, heavy less light class: ln pull {d:+.2f} +- {2 * np.hypot(m[2][1], m[0][1]):.2f}")
    open(os.path.join(HERE, "wfi4_after.out"), "w").write("\n".join(out) + "\n")

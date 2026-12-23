"""OPR8 step 4: the fall of companions with a clock soft in the host's halo and stiff outside (criteria section 5). CLF4's clf4_fall.py, unedited text from the tree with MSS1's corrected data and 60 random points; only its table of pulls is replaced. python3 -W ignore -B opr8_comp.py field | need <foot> <red|blue> [sabotage] | grade [sabotage]. CLF4_SCRATCH = the stored speeds of CLF4's corrected run."""
import os, sys; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(ME)); TREE = os.path.join(REPO, "_external_data", "mss1", "light60_new", "closure_2026_12_22", "CLF4_moving_galaxy"); OS = os.environ["OPR8_SCRATCH"]; ARGS = sys.argv[:]; SAB = "sabotage" in ARGS; THS = (.5, .8, .95); MUS = (2., 3.5, 6.3, 10., 16.)
if ARGS[1] == "field":                                                                       # the clock's pull round a charge: ln(pull/a0) against ln x for each charge
    sys.path.insert(0, ME); from opr8_amp import family, np; o = {}; xg = np.exp(np.linspace(np.log(.004), np.log(25), 700)); o["lx"] = np.log(xg)
    for t in THS:
        lnA, x, S, u, Ph, xc, Q, Sc = family(t); ok = np.where(np.isfinite(xc))[0]; o[f"lq{t:g}"] = np.log(Q[ok]); T = []
        for j in ok: f = Q[j] / xg ** 2; T.append(np.where(xg < xc[j], np.log(f / np.maximum(1 - f, 1e-9)), np.interp(-xg, -x, np.log(u[:, j]))))
        o[f"lu{t:g}"] = np.array(T)
    np.savez(OS + "/field.npz", **o); sys.exit()
src = open(TREE + "/clf4_fall.py").read(); src = src[:src.index('if __name__ == "__main__":')]; g_ = {"__name__": "clf4", "__file__": TREE + "/clf4_fall.py"}; sys.argv = ["clf4_fall.py", "module"]
rep = lambda a, b: (src.count(a) == 1 or sys.exit("text not found: " + a)) and src.replace(a, b)
src = rep('OUT = open(os.devnull if MODE == "need" else HERE + ("/clf4_fall_MUTATE.out" if MUT else "/clf4_fall.out"), "w")', 'OUT = open(os.devnull, "w")')
exec(compile(src, "clf4_fall", "exec"), g_); np = g_["np"]; RR, LMs, KPC, A0, a_law, XN, G, MS = (g_[k] for k in ("RR", "LMs", "KPC", "A0", "a_law", "XN", "G", "MS")); z = np.load(OS + "/amp.npz"); Fz = np.load(OS + "/field.npz")
COL = [("none", 0.), ("one", 0.), ("one", 2.), ("one", 3.5), ("one", 10.), ("hand", np.inf)] + [(f"{k}{t:g}", m) for k in ("soft", "can") for t in THS for m in MUS] + [("bare0.8", m) for m in MUS]; g_["COL"] = COL; g_["MUT"] = SAB; NOH = {}
def pulls(foot):
    o = np.zeros((len(RR), len(COL), len(XN), 4)); a0 = A0[foot]; K = G * MS / KPC ** 2 / a0                     # K M / r^2 = Newton's pull in a0, r in kpc
    for ix, x in enumerate(XN):
        for t in range(4):
            Mb = x * 10 ** LMs[t]; Msat = .105 * 10 ** LMs[t]; g = a_law(Mb, 0., a0); gN = G * Mb * MS / (RR * KPC) ** 2; R3 = 52.7 * (Mb / 1e10) ** (1 / 3)
            for ic, (rd, mu) in enumerate(COL):
                if rd == "none": o[:, ic, ix, t] = g; continue
                am = np.ones(len(RR)); m = 1.
                if rd == "one": y = mu * RR / 1e3; h = np.where(RR <= R3, 1., (1 - np.interp(R3, RR, gN / g)) * (1 + y) * np.exp(-y))
                elif rd == "hand": h = np.where(RR <= R3, 1., 0.)
                else:
                    th = rd.lstrip('abcdefghijklmnopqrstuvwxyz'); H = z[f"halo{th}_{foot}_{mu:g}"]; Rt = float(np.interp(np.log10(Mb), z["lb"], H[:, 0])); NOH[foot, th, mu, ix, t] = Rt < 5; R = min(R3, Rt)
                    if R < 5: h = np.zeros(len(RR))
                    else:
                        q = Mb * max(np.interp(R, RR, g / gN) - 1, 1e-6); k = K * (mu / 1e3) ** 2; lq = Fz[f"lq{th}"]; a = np.clip(np.interp(np.log(k * q), lq, np.arange(len(lq))), 0, len(lq) - 1.001); i = int(a); lu = (1 - a + i) * Fz[f"lu{th}"][i] + (a - i) * Fz[f"lu{th}"][i + 1]; xx = mu / 1e3 * RR; fo = K * q / RR ** 2; xc = np.exp(np.interp(np.log(k * q), z[f"lq{th}"], z[f"lx{th}"])); p = np.where(xx < xc, fo / np.maximum(1 - fo, 1e-6), np.exp(np.interp(np.log(xx), Fz["lx"], lu)))
                        h = np.where(RR <= R, 1., np.minimum(p * a0 / g, 1.))
                        if rd.startswith("can"): m = (np.sqrt(1 + 4 / np.maximum(h * g / a0, 1e-12)) - 1) / 2
                        if not rd.startswith("bare"): am = np.where(xx < xc, 1., np.exp(np.interp(np.log(k * m * Msat), z[f"lq{th}"], z[f"la{th}"])))
                o[:, ic, ix, t] = g * (1 + (1 if SAB else -1) * np.minimum(am * h * m / (1 + m), .999))
    return o
SUF = "_sabotage" if SAB else ""
if ARGS[1] == "need":
    import time; t0 = time.time(); f, q = ARGS[2:4]; AC = pulls(f); V = ["main"] if SAB else list(g_["VAR"]); pth = lambda v: f"{OS}/comp_{f}_{q}_{v.replace(' ', '_')}{SUF}.npy"
    print("host masses with no halo of the term: " + ", ".join(f"theta {t} mu {m:g} {np.mean([NOH[k] for k in NOH if k[:3] == (f, f'{t:g}', m)]):.2f}" for t in THS for m in MUS) if q == "red" else "", flush=True)
    for v in V:
        if not os.path.exists(pth(v)): np.save(pth(v), g_["need"](q, v, AC)); print(f, q, v, f"{time.time()-t0:.0f} s", flush=True)
    sys.exit()
sys.path.insert(0, os.path.join(os.path.dirname(TREE), "LVM1_light_and_motion")); import json; from lvm1_grade import Light, cov, je, LT, MO; g_.update(cov=cov, je=je); S = Light(); lone = LT["lone"]; L = []; wd = g_["wd"]; ORD = g_["ORD"]; light = g_["light"]; J = {}
def P(s): L.append(s); print(s, flush=True)
P("OPR8 companions" + (", SABOTAGE: push turned round" if SAB else "") + ". L = measured light over the light the speeds call for; 1 = as light says; errors below 1 in brackets"); LC = {}
for ft in ("canonical", "alt"):
    V = ["main"] if SAB else list(g_["VAR"]); N = {(q, v): np.load(f"{OS}/comp_{ft}_{q}_{v.replace(' ', '_')}{SUF}.npy") for q in ("red", "blue") for v in V}; T = {}
    for row, var, keep in [(v, v, None) for v in V] + [("hosts below z 0.16", "main", S.z < .16), ("hosts with a companion", "main", LT["comp"])]:
        fL = []
        for q, c in (("red", True), ("blue", False)):
            sel = lone & (S.red == c) & (True if keep is None else keep); key = (ft, row if keep is not None else "all", q)
            if key not in LC: LC[key] = light(S, ft, sel, S.weights(sel, "lone", c))
            fL.append(LC[key])
        for ic, cs in enumerate(COL): o = [fL[i](N[q, var][:, ic]) for i, q in enumerate(("red", "blue"))]; e = [np.hypot(x[1], x[2]) for x in o]; w = 1 / np.array(e) ** 2; l = float((w * [x[0] for x in o]).sum() / w.sum()); s = float(np.hypot(w.sum() ** -.5, .1 * l)); T[row, cs] = (l, s, (1 - l) / s)
    rows = list(dict.fromkeys(k[0] for k in T)); P(f"\n[{ft}]")
    for cs in COL: k = min(rows, key=lambda r: T[r, cs][2]); a, b = T["main", cs], T[k, cs]; J[f"{ft}|{cs[0]}|{cs[1]:g}"] = dict(main=a, weakest=b, row=k, word=wd(*b[:2])); P(f"  {cs[0]:8s} mu {cs[1]:4g}: main {a[0]:.2f} +- {a[1]:.2f} ({a[2]:.1f} {wd(*a[:2])}); weakest row {k} {b[0]:.2f} +- {b[1]:.2f} ({b[2]:.1f}) -> {wd(*b[:2])}")
if not SAB:
    o = json.load(open(TREE + "/clf4_fall.json")); d = max(abs(J[f"{f}|one|{m:g}"][k][0] - o[f][f"whole {m:g}"][k][0]) for f in ("canonical", "alt") for m in (0, 2, 3.5, 10) for k in ("main", "weakest")); P(f"\n{'PASS' if d < .01 else 'FAIL'} (e) one stiffness gives CLF4's corrected table back: largest difference of L {d:.4f}")
json.dump(J, open(f"{ME}/opr8_comp{SUF}.json", "w"), indent=0); open(f"{ME}/opr8_comp{SUF}.out", "w").write("\n".join(L) + "\n")

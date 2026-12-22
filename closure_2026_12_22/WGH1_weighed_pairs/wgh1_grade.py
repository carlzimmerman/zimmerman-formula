"""WGH1 step 4 (sections 5 and 7, AMENDMENT_A1.md: no boost correction). python3 -B wgh1_grade.py checks | real | mutate -> wgh1_<mode>.out, wgh1_real.json"""
from wgh1_core import *; from scipy.stats import chi2; NP = 20; mode = sys.argv[1]; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
c, mo, su, cal = np.load(OUTD + "/pairs.npz"), np.load(OUTD + "/model.npz"), np.load(OUTD + "/sums.npz"), np.load(os.path.join(REPO, "_external_data", "lvm1", "light.npz")); S = dict(R=mo["R"], l1=mo["l1"], l2=mo["l2"]); tot = lambda T: np.log10(10 ** T["l1"] + 10 ** T["l2"]); G3 = [g[0] for g in GRP]; ALLR = tuple(range(NR_)); D = {g: {k: c[f"{g}_{k}"] for k in ("R", "l1", "l2", "z", "red", "fresh")} for g in G3}
MED = np.median(np.concatenate([tot(D[g]) for g in G3])); SR = mo["red"]; ON = lambda T: np.ones(len(T["R"]), bool)
ROWS = {"all": {}, "near": dict(g=("near",)), "mid": dict(g=("mid",)), "far": dict(g=("far",)), "near and mid": dict(g=("near", "mid")), "rings within 250": dict(r=tuple(range(9))), "rings beyond 160": dict(r=tuple(range(6, 11))), "sources behind z + 0.3": dict(k="0.3"), "distance below 200": dict(c=lambda T: T["R"] < 200), "distance above 200": dict(c=lambda T: T["R"] >= 200), "light half": dict(c=lambda T: tot(T) < MED), "heavy half": dict(c=lambda T: tot(T) >= MED), "both red": dict(c=lambda T: T["red"] == 2), "not both red": dict(c=lambda T: T["red"] < 2), "old sky": dict(d=lambda T: ~T["fresh"]), "fresh sky": dict(d=lambda T: T["fresh"]), "the replay's recipe": dict(m=3), "with boost correction": dict(b=True)}
SS = dict(S, red=SR)
def parts(o, comp, mut=False):
    """per group: pair rows (lens sum, weight), random sums, model, calibration, rings"""
    out = []
    for g in o.get("g", G3):
        k = o.get("k", "0.2"); s = o.get("c", ON)(D[g]) & o.get("d", ON)(D[g]); O, Rn = su[f"{g}_O{k}"][s], su[f"{g}_R{k}"][:, s]; NR = dict((x[0], x[3]) for x in GRP)[g]; O, R, m = (Rn[0], Rn[1], 1.) if mut else (O, Rn.sum(0), float(NR)); Dg = {a: b[s] for a, b in D[g].items()}; q = o.get("c", ON)(SS); w = weights({a: S[a][q] for a in ("R", "l1", "l2")}, Dg); T = np.array([np.average(t[q], axis=0, weights=w) for t in mo["T"]]); f = float(np.interp(np.median(Dg["z"]), cal["GR"], cal["cal" if k == "0.2" else "cal3"])); X = O[:, 1] - 0.; v = (X ** 2).sum(0) / O[:, 2].sum(0) ** 2; rg = np.zeros(12, bool); rg[list(o.get("r", ALLR))] = True; out.append(dict(O=O, R=R, m=m, T=T, f=f, v=v, rg=rg, boost=o.get("b", False), pt=su[g + "_pt"][s], comp=comp, pl=su[g + "_plant"][s] if not mut and k == "0.2" else None))
    return out
def signal(p, n, plant=False):
    """excess surface density per ring for pair multiplicities n"""
    if plant: return (n @ p["pl"]) / (n @ p["O"][:, 2])
    W = n @ p["R"][:, 2]; own = W if p["boost"] else p["m"] * (n @ p["O"][:, 2]); return p["f"] * (p["m"] * (n @ p["O"][:, p["comp"]]) / own - (n @ p["R"][:, p["comp"]]) / W)
def alpha(ps, ns, im=0, plant=False): a = b = 0.; w = [np.where(p["rg"], p["T"][0] / (p["f"] ** 2 * p["v"]), 0) for p in ps]; a = sum((w_ * signal(p, n, plant)).sum() for w_, p, n in zip(w, ps, ns)); b = sum((w_ * p["T"][im]).sum() for w_, p in zip(w, ps)); return a / b
def errs(ps, im=0, nb=1000):
    one = [np.ones(len(p["O"])) for p in ps]; j = np.array([alpha(ps, [(p["pt"] != t).astype(float) for p in ps], im) for t in range(NP)]); rng = np.random.default_rng(5); bt = [alpha(ps, [np.bincount(rng.integers(0, len(o), len(o)), minlength=len(o)).astype(float) for o in one], im) for _ in range(nb)]; return alpha(ps, one, im), math.sqrt((NP - 1) / NP * ((j - j.mean()) ** 2).sum()), float(np.std(bt))
def rowof(o, comp=0, mut=False, nb=1000):
    ps = parts(o, comp, mut); im = o.get("m", 0); a, ej, eb = errs(ps, im, nb); one = [np.ones(len(p["O"])) for p in ps]; v = [alpha(ps, one, k) for k in (0, 1, 2)]; st = max(ej, eb); q = parts(dict(o, b=not o.get("b", False)), comp, mut); sy = math.sqrt((.03 * a) ** 2 + ((max(v) - min(v)) / 2) ** 2 + ((alpha(q, one, im) - a) / 2) ** 2); return dict(n=int(sum(map(len, one))), alpha=a, jack=ej, boot=eb, stat=st, syst=sy, total=math.hypot(st, sy), recipes=v + [alpha(ps, one, 3)])
if mode == "checks":
    ps = parts({}, 1); one = [np.ones(len(p["O"])) for p in ps]; bad = 0
    def ck(ok, s):
        global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
    a = alpha(ps, one, plant=True); ck(abs(a - 1) < .02, f"(a) model planted source by source: alpha {a:.4f}")
    r = rowof({}, 1); X = np.array([signal(p, o)[:NR_] / np.sqrt(p["f"] ** 2 * p["v"])[:NR_] for p, o in zip(ps, one)]); x2 = (X ** 2).sum(); ck(abs(r["alpha"]) < 3 * r["stat"] and chi2.sf(x2, X.size) > .01, f"(b) cross shear: alpha_x {r['alpha']:+.3f} +- {r['jack']:.3f} (jackknife), {r['boot']:.3f} (bootstrap); chi-square {x2:.1f} for {X.size}, p {chi2.sf(x2, X.size):.2f}")
    bo = lambda p, n: p["m"] * (n @ p["O"][:, 2]) / (n @ p["R"][:, 2]); rng = np.random.default_rng(4); B = np.array([bo(p, o) for p, o in zip(ps, one)])[:, :NR_]; eB = np.array([np.std([bo(p, np.bincount(rng.integers(0, len(o), len(o)), minlength=len(o))) for _ in range(300)], 0) for p, o in zip(ps, one)])[:, :NR_]; ck(((B - 1) / eB).max() < 3, f"(c, A1) no ring with an excess of sources: highest {((B - 1) / eB).max():.1f} errors; boost by group and ring: " + " | ".join(" ".join(f"{x:.2f}" for x in b) for b in B))
    P(f"noise forecast: alpha to {1 / math.sqrt(sum(((p['T'][0] ** 2 / (p['f'] ** 2 * p['v']))[p['rg']]).sum() for p in ps)):.3f} from the cross shear, rings taken as independent")
    for g, p in zip(G3, ps): P(f"model {g}: " + " ".join(f"{x:.1f}" for x in p["T"][0][:NR_]) + "; error " + " ".join(f"{x:.1f}" for x in p["f"] * np.sqrt(p["v"][:NR_])) + f"; calibration {p['f']:.3f}")
    P("ALL PASS" if not bad else f"{bad} FAIL")
elif mode == "mutate": r = rowof({}, 0, True); P(f"(d) MUTATE, random points in place of the pairs: alpha {r['alpha']:+.3f} +- {r['stat']:.3f} -> " + ("PASS, no signal" if abs(r["alpha"]) < 3 * r["stat"] else "FAIL"))
else:
    assert "ALL PASS" in open(HERE + "/wgh1_checks.out").read() and "PASS" in open(HERE + "/wgh1_mutate.out").read(); J = {}
    for nm, o in ROWS.items(): r = J[nm] = rowof(o); P(f"{nm:24s} {r['n']:5d} pairs: alpha {r['alpha']:.3f} +- {r['stat']:.3f} (jackknife {r['jack']:.3f}, bootstrap {r['boot']:.3f}) +- {r['syst']:.3f} syst = {r['total']:.3f} total; recipes main {r['recipes'][0]:.2f}, c 9 {r['recipes'][1]:.2f}, hosts only {r['recipes'][2]:.2f}, the replay's {r['recipes'][3]:.2f}")
    ps = parts({}, 0); one = [np.ones(len(p["O"])) for p in ps]; iv = [1 / (p["f"] ** 2 * p["v"]) for p in ps]; y = sum(i * signal(p, o) for i, p, o in zip(iv, ps, one)) / sum(iv); t = sum(i * p["T"][0] for i, p in zip(iv, ps)) / sum(iv); e = 1 / np.sqrt(sum(iv)); P("ring, kpc    " + " ".join(f"{x:6.0f}" for x in RC[:NR_])); P("measured     " + " ".join(f"{x:6.1f}" for x in y[:NR_])); P("error        " + " ".join(f"{x:6.1f}" for x in e[:NR_])); P("model        " + " ".join(f"{x:6.1f}" for x in t[:NR_])); a = J["all"]["alpha"]; x2 = (((y - a * t) / e)[:NR_] ** 2).sum(); P(f"shape: chi-square {x2:.1f} for {NR_ - 1}, p {chi2.sf(x2, NR_ - 1):.2f}"); J["ring"] = dict(RC=RC[:NR_].tolist(), y=y[:NR_].tolist(), e=e[:NR_].tolist(), t=t[:NR_].tolist()); json.dump(J, open(HERE + "/wgh1_real.json", "w"), indent=0)
open(f"{HERE}/wgh1_{mode}.out", "w").write("\n".join(LG) + "\n")

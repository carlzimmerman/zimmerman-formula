"""WGH2 step 2 (FROZEN_CRITERIA.md sections 4 to 6): python3 -W ignore -B wgh2_grade.py kids | checks | mutate | real -> wgh2_grade_<mode>.out; real also wgh2_real.json.
kids: known answer (e), WGH1's pairs on KiDS through this program. checks: (a) (b) (c) (f), no tangential signal. mutate: (d), random points in place of the pairs. real: refuses to run unless the others passed."""
from wgh2_core import *; import wfi7_lib as LB; mode = sys.argv[1]; KI = mode == "kids"
c = np.load(X + "/wgh1/pairs.npz" if KI else ST + "/pairs.npz"); su = np.load(ST + ("/sums_kids.npz" if KI else "/sums.npz")); D = {g: {k: c[f"{g}_{k}"] for k in ("R", "l1", "l2", "z", "red")} for g in G3}
for g in G3: D[g]["north"] = N.con(c[g + "_ra"][:, 0]) < 285
if not KI:             # WGH3: which pairs WGH2 had already
    _o = np.load(X + "/wgh2/pairs.npz")
    for g in G3: _s = {(round(float(a), 5), round(float(b), 5)) for a, b in zip(_o[g + "_ra"][:, 0], _o[g + "_de"][:, 0])}; D[g]["seen"] = np.array([(round(float(a), 5), round(float(b), 5)) in _s for a, b in zip(c[g + "_ra"][:, 0], c[g + "_de"][:, 0])])
tot = lambda T: np.log10(10 ** T["l1"] + 10 ** T["l2"]); MED = np.median(np.concatenate([tot(D[g]) for g in G3])); SS = dict(R=MO["R"], l1=MO["l1"], l2=MO["l2"], red=MO["red"]); ON = lambda T: np.ones(len(T["R"]), bool); NG = len(RC); cal = np.load(X + "/lvm1/light.npz")
def hid():
    """H: share of the sources that a galaxy's own light leaves visible, WFI7's light galaxies in the two far bins, on this lane's rings"""
    Z, B = np.load(X + "/wfi7/lens_new.npz"), np.load(X + "/wfi7/bins_new.npz"); return np.interp(np.log(RC), np.log(LB.RM.reshape(-1, 2).mean(1)), N.hidden(B["O"], B["R"], Z["z"], Z["kl"]))
H = np.ones(NG) if KI else hid()
ROWS = {"all": {}, "two far source bins": dict(b=(2, 3)), "sources behind z + 0.3": dict(dz=.3), "no extra-source step": dict(e=False), "box redshifts": dict(s=1), "each galaxy its own mass": dict(m=3)}          # these may turn a word
INFO = {**{g: dict(g=(g,)) for g in G3}, "north": dict(d=lambda T: T["north"]), "south": dict(d=lambda T: ~T["north"]), "pairs WGH2 had": dict(d=lambda T: T["seen"]), "pairs new here": dict(d=lambda T: ~T["seen"]), "rings within 250": dict(r=range(9)), "rings beyond 160": dict(r=range(6, 11)), "distance below 200": dict(c=lambda T: T["R"] < 200), "distance above 200": dict(c=lambda T: T["R"] >= 200), "light half": dict(c=lambda T: tot(T) < MED), "heavy half": dict(c=lambda T: tot(T) >= MED), "both red": dict(c=lambda T: T["red"] == 2), "not both red": dict(c=lambda T: T["red"] < 2), **{f"without source bin {b + 1}": dict(b=tuple(x for x in range(4) if x != b)) for b in (1, 2, 3)}}
def parts(o, mut=False):
    """per group: for every source bin that counts, sums of pairs and of random points with the bending averaged over the bin; model; rings"""
    out = []
    for g in o.get("g", G3):
        s = o.get("c", ON)(D[g]) & o.get("d", ON)(D[g]); Dg = {a: b[s] for a, b in D[g].items()}; q = o.get("c", ON)(SS); w = weights({a: SS[a][q] for a in ("R", "l1", "l2")}, Dg); T = np.array([np.average(t[q], axis=0, weights=w) for t in MO["T"]]); O, R, m = su[g + "_O"][:, s], su[g + "_R"][:, :, s], float(NRAND); O, R, m = (R[0], R[1], 1.) if mut else (O, R.sum(0), m); B = []
        for b in ((0,) if KI else o.get("b", range(4))):
            k = np.ones(len(O[b])) if KI else N.bend(Dg["z"], b, o.get("s", 0)) * (ZM[b] > Dg["z"] + o.get("dz", .2))
            if (k > 0).any(): f = lambda Y: np.concatenate([Y[b][:, :2] * k[:, None, None], Y[b][:, 2:3] * (k ** 2)[:, None, None]] + ([Y[b][:, 5:6] * (k ** 2)[:, None, None]] if Y.shape[2] > 5 else []), 1); B.append((f(O), f(R), b))
        rg = np.zeros(NG, bool); rg[list(o.get("r", range(NR_)))] = True; p = dict(B=B, m=m, T=T, f=float(np.interp(np.median(Dg["z"]), cal["GR"], cal["cal"])) if KI else 1., rg=rg, e=o.get("e", not KI), pt=su[g + "_pt"][s], n=int(s.sum())); one = np.ones(p["n"]); E = extra(p, one); x = sum(e * o_[:, 1] for e, (o_, _, _) in zip(E, B)); p["v"] = (x ** 2).sum(0) / sum(o_[:, 2].sum(0) for o_, _, _ in B) ** 2; out.append(p)
    return out
def extra(p, n):
    """per source bin and ring: (sources round the pairs over random points, over the same at 630 to 1000 kpc) / H"""
    if not p["e"]: return [np.ones(NG) for _ in p["B"]]
    E = []
    for O, R, _ in p["B"]:
        with np.errstate(all="ignore"): C_ = n @ O[:, 2] / (n @ R[:, 2] / p["m"]); E.append(np.nan_to_num(C_ / C_[-1] / H, posinf=0))      # a bin without sources in this draw has no weight either
    return E
def signal(p, n, comp=0, plant=False):
    E = extra(p, n); W = sum(n @ O[:, 2] for O, _, _ in p["B"]); S = sum(e * (n @ O[:, 3 if plant else comp]) for e, (O, _, _) in zip(E, p["B"])) / W
    return S if plant else p["f"] * (S - sum(n @ R[:, comp] for _, R, _ in p["B"]) / sum(n @ R[:, 2] for _, R, _ in p["B"]))
def alpha(ps, ns, im=0, **k):
    w = [np.where(p["rg"], p["T"][0] / (p["f"] ** 2 * p["v"]), 0) for p in ps]; return sum((a * signal(p, n, **k)).sum() for a, p, n in zip(w, ps, ns)) / sum((a * p["T"][im]).sum() for a, p in zip(w, ps))
def rowof(o, comp=0, mut=False, nb=1000):
    ps = parts(o, mut); im = o.get("m", 0); one = [np.ones(p["n"]) for p in ps]; k = dict(comp=comp); a = alpha(ps, one, im, **k); j = np.array([alpha(ps, [(p["pt"] != t).astype(float) for p in ps], im, **k) for t in range(NP)]); rng = np.random.default_rng(5); bt = np.std([alpha(ps, [np.bincount(rng.integers(0, p["n"], p["n"]), minlength=p["n"]).astype(float) for p in ps], im, **k) for _ in range(nb)]); j = math.sqrt((NP - 1) / NP * ((j - j.mean()) ** 2).sum()); st = max(j, bt)
    v = [alpha(ps, one, i, **k) for i in range(4)]; r = dict(n=sum(p["n"] for p in ps), alpha=a, jack=j, boot=float(bt), stat=st, recipes=v, recipe=(max(v[:3]) - min(v[:3])) / 2)
    if not KI: q = lambda **u: (alpha(parts(dict(o, **u), mut), one, im, **k) - a) / 2; r["extra"], r["shape"] = q(e=not o.get("e", True)), q(s=1 - o.get("s", 0)); r["syst"] = math.sqrt((.03 * a) ** 2 + r["recipe"] ** 2 + r["extra"] ** 2 + r["shape"] ** 2); r["total"] = math.hypot(st, r["syst"])
    return r
if mode == "kids":       # amendment A1: judged with WGH1's own random points (10 to 20 per member, whose noise is 0.024); the value with this lane's 200 is printed beside
    r = rowof({}); mine = {k: su[k] for k in su.files}; A = np.load(X + "/wgh1/sums.npz"); ps = []; half = []
    for h in (0, 1): su = {k: (v[h:h + 1] if k.endswith("_R") else v) for k, v in mine.items()}; NRAND /= 2; q = parts({}); half.append(alpha(q, [np.ones(p["n"]) for p in q])); NRAND *= 2
    for g, _, _, nr in GRP: su = {**mine, g + "_R": A[g + "_R0.2"][:, None]}; keep, NRAND = NRAND, nr; ps += parts(dict(g=(g,))); NRAND = keep
    a = alpha(ps, [np.ones(p["n"]) for p in ps]); ck(abs(a - .8765) < .02, f"(e) WGH1's {r['n']} pairs on KiDS, this program's sums with WGH1's random points: alpha {a:.4f}; WGH1 has 0.8765"); P(f"    with this lane's {NRAND:.0f} random points per member: alpha {r['alpha']:.3f} +- {r['stat']:.3f} (statistical); its two halves {half[0]:.3f} and {half[1]:.3f}"); json.dump(dict(alpha=r["alpha"], stat=r["stat"], recipe=r["recipe"]), open(HD + "/wgh2_kids.json", "w")); verdict()
elif mode == "checks":
    ps, p0 = parts({}), parts(dict(e=False)); one = [np.ones(p["n"]) for p in ps]; a, a2 = alpha(p0, one, plant=True), alpha(ps, one, plant=True); P("H on these rings: " + " ".join(f"{x:.3f}" for x in H)); ck(abs(a - 1) < .02, f"(a) model planted source by source: alpha {a:.4f}"); r = rowof({}, 1); x = np.array([signal(p, o, 1)[:NR_] / np.sqrt(p["v"])[:NR_] for p, o in zip(ps, one)]); x2 = (x ** 2).sum(); ck(abs(r["alpha"]) < 3 * r["stat"] and chi2.sf(x2, x.size) > .01, f"(b) cross shear: alpha_x {r['alpha']:+.3f} +- {r['jack']:.3f} (jackknife), {r['boot']:.3f} (bootstrap); chi-square {x2:.1f} for {x.size}, p {chi2.sf(x2, x.size):.2f}")
    ck(abs(a2 - a) < .10, f"(c) the extra-source step changes the planted answer by {a2 - a:+.3f}")
    for g, p, o in zip(G3, ps, one):
        for e, (_, _, b) in zip(extra(p, o), p["B"]): P(f"    {g}, source bin {b + 1}: factor " + " ".join(f"{v:.2f}" for v in e[:NR_]))
    P(f"(f) noise forecast: alpha to {1 / math.sqrt(sum(((p['T'][0] ** 2 / p['v'])[p['rg']]).sum() for p in ps)):.3f} from the cross shear, rings taken as independent")
    for g, p in zip(G3, ps): P(f"    model {g}: " + " ".join(f"{v:.1f}" for v in p["T"][0][:NR_]) + "; error " + " ".join(f"{v:.1f}" for v in np.sqrt(p["v"][:NR_])))
    verdict()
elif mode == "mutate": r = rowof({}, 0, True); ck(abs(r["alpha"]) < 3 * r["stat"], f"(d) MUTATE, random points in place of the pairs: alpha {r['alpha']:+.3f} +- {r['stat']:.3f}"); verdict()
else:
    for m in ("kids", "checks", "mutate"): assert "ALL PASS" in open(f"{HD}/wgh2_grade_{m}.out").read(), m
    J = {}
    for part in (ROWS, INFO):
        P("rows that may turn a word" if part is ROWS else "rows for information")
        for nm, o in part.items(): r = J[nm] = rowof(o); P(f"  {nm:26s} {r['n']:5d} pairs: alpha {r['alpha']:.3f} +- {r['stat']:.3f} (jackknife {r['jack']:.3f}, bootstrap {r['boot']:.3f}) +- {r['syst']:.3f} syst (recipes {r['recipe']:.3f}, extra sources {r['extra']:+.3f}, redshift shape {r['shape']:+.3f}) = {r['total']:.3f} total")
    ps = parts({}); one = [np.ones(p["n"]) for p in ps]; iv = [1 / p["v"] for p in ps]; y = sum(i * signal(p, o) for i, p, o in zip(iv, ps, one)) / sum(iv); t = sum(i * p["T"][0] for i, p in zip(iv, ps)) / sum(iv); e = 1 / np.sqrt(sum(iv)); a = J["all"]["alpha"]; x2 = (((y - a * t) / e)[:NR_] ** 2).sum()
    for lab, v in (("ring, kpc", RC), ("measured", y), ("error", e), ("model", t)): P(f"{lab:10s}" + " ".join(f"{q:6.{0 if v is RC else 1}f}" for q in v[:NR_]))
    P(f"shape: chi-square {x2:.1f} for {NR_ - 1}, p {chi2.sf(x2, NR_ - 1):.2f}"); J["ring"] = dict(RC=RC[:NR_].tolist(), y=y[:NR_].tolist(), e=e[:NR_].tolist(), t=t[:NR_].tolist()); json.dump(J, open(HD + "/wgh2_real.json", "w"), indent=0)
done("grade_" + mode)

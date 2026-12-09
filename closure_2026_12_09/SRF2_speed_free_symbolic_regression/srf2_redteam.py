"""
SRF2 red team (DEPARTURES D2): every frozen survivor in front_graded.csv is checked by
  R1  the fixed A6 measured on the applied correction clip(F, -3, 0)   (line 0.20 dex)
  R2  0.05 dex Gaussian jitter of M_star, M_gas, r_h (seeds 0-4), features rebuilt, frozen re-grade: SURVIVES >= 4 / 5
  R3  unit zero-points: lmb, lms, lsig, lgk re-referenced by +-0.5 dex, lrh by +-0.3 dex; decimal constants refit by
      the GP's constant hill-climb on the section-5 surrogate (300 steps, seed 0); frozen re-grade: SURVIVES in all 4
Printed beside the frozen word; changes no word.

Run:  python3 -B srf2_redteam.py [nproc]   -> srf2_redteam.out / .json, survivors.csv
"""
import os, sys, re, json, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srf2_core as C   # noqa: E402

OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


LIT = re.compile(r"(?<![A-Za-z0-9_.])\d+\.\d*(?:[eE][+-]?\d+)?")
NS_GP = dict(exp=lambda a: np.exp(np.clip(a, -50, 50)), log=lambda a: np.log(np.abs(a)), sq=np.square,
             tanh=np.tanh, min=np.minimum, max=np.maximum)
NS_PY = dict(exp=np.exp, log=np.log, sqrt=np.sqrt, Abs=np.abs)


def compile_expr(expr, feats):
    """returns (template, consts, make(consts) -> fn(X))"""
    if "[x_i =" in expr:
        body = expr.split("   [x_i =")[0]
        names = ["x%d" % i for i in range(len(feats))]
        ns0 = NS_PY
    else:
        body = expr
        names = list(feats)
        ns0 = NS_GP
    consts = [float(m.group()) for m in LIT.finditer(body)]
    k = iter(range(len(consts)))
    tmpl = LIT.sub(lambda m: "C[%d]" % next(k), body)
    code = compile(tmpl, "<expr>", "eval")

    def make(cv):
        cv = np.asarray(cv, float)

        def fn(X):
            ns = dict(ns0)
            ns["C"] = cv
            for j, nm in enumerate(names):
                ns[nm] = X[:, j]
            with np.errstate(all="ignore"):
                return eval(code, {"__builtins__": {}}, ns)
        return fn
    return tmpl, consts, make


GD = {}


def check(row):
    D = GD["D"]; cols = GD["cols"]
    foot, e = row["foot"], int(row["entry"])
    feats = [C.FEATS_ALL[c] for c in cols]
    tmpl, c0, make = compile_expr(row["expr"], feats)
    sz, nc = int(row["size"]), int(row["nconst"])
    Pr = C.Problem(D, foot, e, cols)
    fn0 = make(c0)
    g0 = Pr.grade_fn(fn0, row["expr"], sz, nc)
    out = dict(foot=foot, entry=e, expr=row["expr"], frozen=bool(g0.get("SURVIVES")), hud=g0.get("hud_after"),
               rms=g0.get("rms"))
    # R1
    w1, _ = C.a6_min(lambda XX: np.clip(fn0(XX), -3, 0), Pr.Xrows, Pr.feats)
    out["R1_w"] = w1
    out["R1"] = bool(w1 >= 0.20)
    # R2
    surv, r2d = [], []
    for sd in range(5):
        rng = np.random.default_rng(sd)
        Xj = []
        for (Ms, Mg, rh, MHI) in D.raw:
            a, b, c = 10 ** rng.normal(0, 0.05, 3)
            f = C.feats_of(Ms * a, Mg * b, rh * c, MHI * b)
            Xj.append([f[k] for k in C.FEATS_ALL])
        Xj = np.array(Xj)[:, cols]
        Pj = C.Problem(D, foot, e, cols)
        Pj.X = Xj
        Pj.Xrows = np.vstack([Xj[:D.nH], Xj[D.sr_idx]])
        g = Pj.grade_fn(fn0, row["expr"], sz, nc)
        surv.append(bool(g.get("SURVIVES")))
        r2d.append(dict(hud=g.get("hud_after"), rms=g.get("rms"), fails=g.get("fails", ["non-finite"])))
    out["R2_detail"] = r2d
    out["R2_n"] = int(sum(surv))
    out["R2"] = bool(sum(surv) >= 4)
    # R3
    r3 = []
    for lab, shift in (("mass+0.5", {"lmb": .5, "lms": .5, "lsig": .5, "lgk": .5, "lsigs": .5}),
                       ("mass-0.5", {"lmb": -.5, "lms": -.5, "lsig": -.5, "lgk": -.5, "lsigs": -.5}),
                       ("rad+0.3", {"lrh": .3}), ("rad-0.3", {"lrh": -.3})):
        Ps = C.Problem(D, foot, e, cols)
        dv = np.array([shift.get(f, 0.0) for f in Ps.feats])
        Ps.X = Ps.X - dv
        Ps.Xrows = Ps.Xrows - dv
        rng = np.random.default_rng(0)
        cv = np.array(c0, float)
        best = Ps.surrogate_fn(make(cv), sz)
        if len(cv):
            for _ in range(300):
                tr = cv.copy()
                m = rng.random(len(cv)) < 0.7
                tr[m] = tr[m] * (1 + 0.2 * rng.normal(size=m.sum())) + 0.05 * rng.normal(size=m.sum())
                s_ = Ps.surrogate_fn(make(tr), sz)
                if s_ < best:
                    best, cv = s_, tr
        g = Ps.grade_fn(make(cv), row["expr"], sz, nc)
        r3.append(dict(lab=lab, surv=bool(g.get("SURVIVES")), hud=g.get("hud_after"), rms=g.get("rms"),
                       fails=g.get("fails")))
    out["R3_detail"] = r3
    out["R3"] = bool(all(x["surv"] for x in r3))
    out["RED"] = bool(out["frozen"] and out["R1"] and out["R2"] and out["R3"])
    return out


def main():
    import multiprocessing as mp
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    GD["D"] = C.Data()
    GD["cols"] = json.load(open(os.path.join(HERE, "srf2_leak.json")))["clean_cols"]
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "front_graded.csv"))) if r["SURVIVES"] == "True"]
    P("SRF2 red team (DEPARTURES D2) on %d frozen survivors; changes no word; kappa = 1/2 and 5.41 FITTED" % len(rows))
    with mp.get_context("fork").Pool(nproc, initializer=lambda: os.nice(5)) as pool:
        res = pool.map(check, rows, chunksize=1)
    res_by = {}
    for f in C.FOOTS:
        rf = [r for r in res if r["foot"] == f]
        n = len(rf)
        c = dict(frozen=sum(r["frozen"] for r in rf), R1=sum(r["R1"] for r in rf), R2=sum(r["R2"] for r in rf),
                 R3=sum(r["R3"] for r in rf), R12=sum(r["R1"] and r["R2"] for r in rf), RED=sum(r["RED"] for r in rf))
        res_by[f] = c
        P(f"\n[{f}] frozen survivors {n} (re-graded SURVIVES {c['frozen']}); pass R1 {c['R1']}, R2 {c['R2']}, "
          f"R3 {c['R3']}; R1 and R2 {c['R12']}; RED-TEAM SURVIVORS (R1, R2, R3) {c['RED']}")
        from collections import Counter
        c2 = Counter(x for r in rf for d in r["R2_detail"] for x in d["fails"])
        c3 = Counter(x for r in rf for d in r["R3_detail"] for x in (d["fails"] or ["non-finite"]))
        P(f"  R2 failing lines over {5 * n} jitter grades: {dict(c2)}")
        P(f"  R3 failing lines over {4 * n} zero-point grades: {dict(c3)}")
        dh = [d["hud"] - r["hud"] for r in rf for d in r["R2_detail"] if d["hud"] is not None]
        if dh:
            P(f"  R2 HUD-median change under jitter: median {np.median(dh):+.3f}, 16-84 % "
              f"{np.percentile(dh, 16):+.3f} / {np.percentile(dh, 84):+.3f}")
        for r in sorted(rf, key=lambda r: (-r["RED"], -(r["R1"] + r["R2"] + r["R3"]), -r["hud"]))[:25]:
            P(f"  E{r['entry']} R1 {'Y' if r['R1'] else '.'} (w {r['R1_w']:.2f}) R2 {r['R2_n']}/5 R3 "
              f"{''.join('Y' if x['surv'] else '.' for x in r['R3_detail'])} HUD {r['hud']:+.3f} rms {r['rms']:.4f} "
              f":: {r['expr'][:100]}")
    json.dump(dict(counts=res_by, rows=res), open(os.path.join(HERE, "srf2_redteam.json"), "w"), indent=1,
              default=float)
    with open(os.path.join(HERE, "survivors.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["foot", "entry", "hud_after", "rms", "R1_width_applied", "R1", "R2_of5", "R2", "R3_mass+",
                    "R3_mass-", "R3_rad+", "R3_rad-", "R3", "RED_TEAM_SURVIVOR", "expr"])
        for r in res:
            w.writerow([r["foot"], r["entry"], "%.4f" % r["hud"], "%.5f" % r["rms"], "%.3f" % r["R1_w"], r["R1"],
                        r["R2_n"], r["R2"]] + [x["surv"] for x in r["R3_detail"]] + [r["R3"], r["RED"], r["expr"]])
    open(os.path.join(HERE, "srf2_redteam.out"), "w").write("\n".join(OUT) + "\n")
    # machine-readable survivors for the hold-out lane (HLD1); no hold-out data is read here
    feats = [C.FEATS_ALL[c] for c in GD["cols"]]
    recipe = {
        "lmb": "log10(M_b / 1e8 Msun), M_b = M_star + 1.33 M_HI", "lms": "log10(M_star / 1e8 Msun)",
        "lrh": "log10(r_h / kpc), r_h the half-light radius", "lsig": "log10(M_b / (2 pi r_h^2) / 1e7 Msun kpc^-2)",
        "lgk": "log10(G M_b / (3 r_h)^2 / 1e-10 m s^-2)",
        "lq": "log10(r_h / R_HI,W), R_HI,W = 0.5 * 10**(0.506 log10(M_HI / Msun) - 3.293) kpc (Wang+2016)"}
    for f in C.FOOTS:
        L = []
        for r in res:
            if r["foot"] != f:
                continue
            tmpl, c0, _ = compile_expr(r["expr"], feats)
            pysr = "[x_i =" in r["expr"]
            L.append(dict(expr=r["expr"], template=tmpl, constants=c0, entry=r["entry"],
                          variables=(["x%d" % i for i in range(len(feats))] if pysr else feats),
                          namespace=("numpy: exp, log (natural), sqrt" if pysr else
                                     "exp(a) = np.exp(clip(a, -50, 50)); log(a) = ln|a|; sq = square; tanh; "
                                     "min/max = elementwise"),
                          hud_after=r["hud"], rms=r["rms"], R1=r["R1"], R2_of5=r["R2_n"], R3=r["R3"],
                          RED_TEAM_SURVIVOR=r["RED"]))
        json.dump(dict(footing=f, a0=C.A0[f], feature_order=feats, feature_recipe={k: recipe[k] for k in feats},
                       how_to_apply=("F = clip(template(C=constants, vars=features), -3, 0) per galaxy; entry 1: "
                                     "nu' = clip(nu 10^F, 1, nu); 2: nu' = nu_law(y 10^-F); 3: nu' = 1 + (nu - 1)"
                                     "(1 + 1/y)^F; nu_law(y) = 1/2 + sqrt(1/4 + 1/y); D' = D + log10(nu / nu')"),
                       survivors=L),
                  open(os.path.join(HERE, "survivors_%s.json" % f), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()

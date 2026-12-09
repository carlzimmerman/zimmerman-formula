"""
SRF2 stage 3 (FROZEN_CRITERIA section 8, DEPARTURES D2): the other formula-reachable rows, for RED-TEAM SURVIVORS, or,
if there are none, the five frozen survivors that pass the most red-team checks (ties: lower G10a rms).

  G10b  QX11's tilt t = median U(0 < Vflat < 100) - median U(Vflat > 150) over Q <= 2, i >= 30. Here U is PD1's
        per-galaxy refit Upsilon (the A4 fit), so the number printed is the SHIFT dt the correction causes on PD1's
        fit, added to the committed QX11 t (+0.170 / +0.090) as a proxy. Line |t| <= 0.15. Vflat enters only as the
        gate's own grouping, never as a feature.
  G10d  QX18's 7 ellipticals (Humphrey+2006, Kroupa M*/L_K): F evaluated on their features (M_HI = 0). The entries only
        weaken the phantom and G10d's D is already > 0, so any F < 0 there moves D further from the line; F = 0 at all
        seven leaves G10d unchanged. A feature undefined without gas (lq) makes the row NOT COMPUTABLE.
  G1, G3, G4, G5, G9, G6  statement: every entry has 1 <= nu' <= nu, so no field rises anywhere; rows that pass because
        the phantom is screened or small cannot be broken. G6 (outer globular clusters) is Newtonian-favoured; a
        weakened phantom moves it toward Newton.

Run:  python3 -B srf2_stage3.py   -> srf2_stage3.out / .json
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srf2_core as C          # noqa: E402
import srf2_redteam as R       # noqa: E402

OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


QX11_T = {"canonical": 0.170, "alt": 0.090}


def main():
    D = C.Data()
    cols = json.load(open(os.path.join(HERE, "srf2_leak.json")))["clean_cols"]
    feats = [C.FEATS_ALL[c] for c in cols]
    RT = json.load(open(os.path.join(HERE, "srf2_redteam.json")))["rows"]
    red = [r for r in RT if r["RED"]]
    if red:
        chosen, why = red, "RED-TEAM SURVIVORS"
    else:
        chosen = sorted(RT, key=lambda r: (-(int(r["R1"]) + r["R2_n"] / 5 + sum(x["surv"] for x in r["R3_detail"]) / 4),
                                           r["rms"]))[:5]
        why = "no RED-TEAM SURVIVOR; the five frozen survivors passing the most red-team checks"
    P(f"SRF2 stage 3 on {len(chosen)} expressions ({why}); information only; changes no word")
    cat = C.K.load_sparc_cat()
    vfl = np.array([cat[n]["Vflat"] for n in D.names_sp]); good = np.array([cat[n]["Q"] <= 2 and cat[n]["inc"] >= 30
                                                                           for n in D.names_sp])
    lo, hi = good & (vfl > 0) & (vfl < 100), good & (vfl > 150)
    ell = []
    for ln in open(os.path.join(C.REPO, "real_research", "data", "humphrey2006_ellipticals.tsv")):
        if ln.startswith("#") or ln.startswith("name") or not ln.strip():
            continue
        p = ln.split("\t")
        Ms = float(p[9]) * float(p[2]) * 1e11
        rh = float(p[4])
        with np.errstate(all="ignore"):
            f = dict(lmb=math.log10(Ms / 1e8), lms=math.log10(Ms / 1e8), fg=0.0, lrh=math.log10(rh),
                     lsig=math.log10(Ms / (2 * math.pi * rh ** 2) / 1e7),
                     lsigs=math.log10(Ms / (2 * math.pi * rh ** 2) / 1e7),
                     lgk=math.log10(C.K.G * Ms * C.K.MSUN / (3 * rh * C.K.KPC) ** 2 / 1e-10), lq=float("nan"))
        ell.append([f[k] for k in feats])
    XE = np.array(ell)
    res = []
    for r in chosen:
        f = r["foot"]
        _, c0, make = R.compile_expr(r["expr"], feats)
        fn = make(c0)
        Pr = C.Problem(D, f, r["entry"], cols)
        with np.errstate(all="ignore"):
            F = np.clip(np.broadcast_to(np.asarray(fn(Pr.X), float), (Pr.X.shape[0],)), -3, 0)
        Fsp = F[D.nH:]
        _, _, u0 = D.pd1_grade(f, np.zeros(len(D.names_sp)), r["entry"], per_galaxy=True)
        _, _, u1 = D.pd1_grade(f, Fsp, r["entry"], per_galaxy=True)
        t0 = float(np.median(u0[lo]) - np.median(u0[hi])); t1 = float(np.median(u1[lo]) - np.median(u1[hi]))
        tg = QX11_T[f] + (t1 - t0)
        with np.errstate(all="ignore"):
            FE = np.broadcast_to(np.asarray(fn(XE), float), (XE.shape[0],))
        if not np.all(np.isfinite(FE)):
            g10d = "NOT COMPUTABLE (a feature is undefined for gas-free ellipticals)"
        else:
            FEc = np.clip(FE, -3, 0)
            g10d = ("UNCHANGED (F = 0 at all 7)" if np.all(FEc == 0) else
                    f"WORSENS (F < 0 at {int((FEc < 0).sum())} of 7, min {FEc.min():+.2f}: D moves above +0.21 / +0.19)")
        rec = dict(foot=f, entry=r["entry"], expr=r["expr"], t_pd1_0=t0, t_pd1=t1, dt=t1 - t0, G10b_proxy=tg,
                   G10b_proxy_pass=bool(abs(tg) <= 0.15), G10d=g10d)
        res.append(rec)
        P(f"\n[{f}] E{r['entry']} :: {r['expr'][:110]}")
        P(f"  red team: R1 {r['R1']} R2 {r['R2_n']}/5 R3 {''.join('Y' if x['surv'] else '.' for x in r['R3_detail'])}")
        P(f"  G10b: PD1 tilt {t0:+.3f} -> {t1:+.3f} (dt {t1 - t0:+.3f}); QX11 t + dt = {tg:+.3f} vs |t| <= 0.15 "
          f"(committed {QX11_T[f]:+.3f}: {'NOT DECIDED (RED TEAM)' if f == 'canonical' else 'PASSES'}) -> proxy "
          f"{'inside' if abs(tg) <= 0.15 else 'outside'}")
        P(f"  G10d: {g10d}")
        P("  G1, G3, G4, G5, G9: cannot be broken (1 <= nu' <= nu at every point). G6: moved toward Newton, which the "
          "outer clusters favour.")
    # G10b proxy for every frozen survivor (information)
    allg = {}
    for r in RT:
        f = r["foot"]
        _, c0, make = R.compile_expr(r["expr"], feats)
        Pr = C.Problem(D, f, r["entry"], cols)
        with np.errstate(all="ignore"):
            F = np.clip(np.broadcast_to(np.asarray(make(c0)(Pr.X), float), (Pr.X.shape[0],)), -3, 0)
        _, _, u1 = D.pd1_grade(f, F[D.nH:], r["entry"], per_galaxy=True)
        _, _, u0 = D.pd1_grade(f, np.zeros(len(D.names_sp)), r["entry"], per_galaxy=True)
        dt = float((np.median(u1[lo]) - np.median(u1[hi])) - (np.median(u0[lo]) - np.median(u0[hi])))
        allg.setdefault(f, []).append(dt)
    for f, v in allg.items():
        v = np.array(v)
        P(f"\n[{f}] G10b proxy over all {len(v)} frozen survivors: dt median {np.median(v):+.3f} (min {v.min():+.3f}, "
          f"max {v.max():+.3f}); QX11 t + dt inside |t| <= 0.15: {int((np.abs(QX11_T[f] + v) <= 0.15).sum())}")
    res.append(dict(all_survivors_G10b={f: dict(n=len(v), dt_median=float(np.median(v)), dt_min=float(np.min(v)),
                                                 inside=int((np.abs(QX11_T[f] + np.array(v)) <= 0.15).sum()))
                                        for f, v in allg.items()}))
    json.dump(res, open(os.path.join(HERE, "srf2_stage3.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "srf2_stage3.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""VKZ2 stage 2 driver: planted layers (M1), recovery table (M3-M5), grading (K4-K6), controls (C2, C4), MUTATE.
  python3 -I vkz2s2_run.py plant    --cache DIR
  python3 -I vkz2s2_run.py controls --cache DIR
  python3 -I vkz2s2_run.py grade    --cache DIR [--mutate]
kappa = 1/2 FITTED. Adopts nothing.
"""
import os, sys, json, math, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vkz2s2_kz as K   # noqa: E402

GALS = ["NGC0891", "UGC04278", "UGC08286", "UGC08550", "UGC01281"]
NRING = 10


def rings(q):
    r_out = 1.25 * q["meta"]["RHI"]
    e = np.linspace(0, r_out, NRING + 1)
    return 0.5 * (e[1:] + e[:-1]), r_out


def hfun(Rk, h):
    return lambda R: np.interp(R, Rk, h, left=h[0], right=h[-1])


def plant(cache):
    os.makedirs(os.path.join(cache, "kz"), exist_ok=True)
    for g in GALS:
        q = K.galaxy(g); Rk, r_out = rings(q)
        sig = 9.0 - 2.0 * Rk / r_out
        for P in ("A", "H"):
            out = os.path.join(cache, "kz", f"{g}_planted_{P}.json")
            if os.path.exists(out):
                continue
            h = np.full(NRING, 0.3)
            for it in range(3):
                F = K.fields(q, hfun(Rk, h), foots=("canonical",))
                if P == "A":
                    kz = F["canonical"]
                else:
                    prm, _ = K.fit_halo(q, F["vb2"], "NFW", 1.0)
                    kz = lambda R, z, prm=prm: F["newton"](R, z) + K.halo_kz("NFW", prm, 1.0, R, z)
                h = np.array([K.h_pred(kz, R, s) for R, s in zip(Rk, sig)])
            json.dump(dict(gal=g, planted=P, R=Rk.tolist(), h=h.tolist(), sigma=sig.tolist(), r_out=r_out), open(out, "w"), indent=1)
            print(g, P, "h", np.round(h, 3).tolist(), flush=True)


def load_fit(cache, tag, g, nr=NRING):
    f = os.path.join(cache, "fits", f"{g}_{tag}.npz")
    if not os.path.exists(f):
        return None
    d = np.load(f); prm = d["prm"]
    inc = float(prm[3])
    return dict(h=np.array([prm[4 + 5 * k + 3] for k in range(nr)]), s=np.array([prm[4 + 5 * k + 2] for k in range(nr)]),
                Sig=np.array([prm[4 + 5 * k] for k in range(nr)]), inc=90 - abs(90 - inc), prm=prm, chi=float(d["chi"]))


def recovery(cache, g):
    """M3/M4 table for galaxy g from its 12 mock fits."""
    rh, rs = [], []
    for P in ("A", "H"):
        pl = json.load(open(os.path.join(cache, "kz", f"{g}_planted_{P}.json")))
        for j in range(6):
            f = load_fit(cache, f"mock{P}{j}", g)
            if f is None:
                continue
            rh.append(f["h"] / np.array(pl["h"])); rs.append(f["s"] / np.array(pl["sigma"]))
    rh, rs = np.array(rh), np.array(rs)
    if len(rh) == 0:
        return None
    mad = lambda a: 1.4826 * np.median(np.abs(a - np.median(a, 0)), 0)
    mh, sh, ms, ss = np.median(rh, 0) - 1, mad(rh), np.median(rs, 0) - 1, mad(rs)
    ok = (np.abs(mh) <= 0.20) & (sh <= 0.35) & (np.abs(ms) <= 0.15) & (ss <= 0.25)
    return dict(n=len(rh), bias_h=mh, scat_h=sh, bias_s=ms, scat_s=ss, resolved=ok, passes=bool(ok.sum() >= 4))


def galaxy_grade(q, Rk, hobs, sobs, eh, es, Rall, hgas, foots=("canonical", "alt")):
    """Per-galaxy Delta tables (readings A, B) per footing; fields built with the given gas thickness per ring."""
    F = K.fields(q, hfun(Rall, np.maximum(hgas, 0.02)), foots=foots)
    kzs, info = K.model_kzs(q, F, foots)
    out = {}
    for ft in foots:
        out[ft] = K.grade(kzs, Rk, hobs, sobs, eh, es, ft)
    return out, info


def sample_word(per_gal, ft, rd):
    names = list(next(iter(per_gal.values()))[ft][rd]["Delta"].keys())
    S = {n: sum(pg[ft][rd]["Delta"][n] for pg in per_gal.values()) for n in names}
    return S


def words_from(DA, DB):
    w, wA, wB = K.final_word(DA, DB)
    return dict(word=w, word_A=wA, word_B=wB, Dmin_A=min(DA.values()), Dmin_B=min(DB.values()),
                Dsph_A=min(v for n, v in DA.items() if n.endswith("q1.0")), Dsph_B=min(v for n, v in DB.items() if n.endswith("q1.0")))


def grade_all(cache, mutate=False):
    rep = dict(galaxies={}, gate=None)
    rec = {}
    for g in GALS:
        r = recovery(cache, g)
        rec[g] = r
        rep["galaxies"][g] = dict(recovery=None if r is None else {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items()})
    n_pass = sum(1 for g in GALS if rec[g] is not None and rec[g]["passes"])
    rep["gate"] = dict(n_pass=n_pass, n_strict=n_pass - (1 if rec["UGC01281"] is not None and rec["UGC01281"]["passes"] else 0),
                       passes=bool(n_pass >= 5))
    gate_gals = [g for g in GALS if rec[g] is not None and rec[g]["passes"]]
    if n_pass < 5:
        rep["word"] = "NOT EVALUABLE (thin layers not resolved: %d of 5 galaxies pass recovery)" % n_pass
        return rep
    per_gal, mocks = {}, {"A": {j: {} for j in range(6)}, "H": {j: {} for j in range(6)}}
    for g in gate_gals:
        q = K.galaxy(g); Rk, _ = rings(q); r = rec[g]; ok = r["resolved"]
        f = load_fit(cache, "pass2", g)
        hobs = f["h"] * (1.5 if mutate else 1.0); sobs = f["s"]
        eh = hobs * r["scat_h"]; es = sobs * r["scat_s"]
        tab, info = galaxy_grade(q, Rk[ok], hobs[ok], sobs[ok], eh[ok], es[ok], Rk, hobs)
        per_gal[g] = tab
        gg = rep["galaxies"][g]
        gg.update(n_res=int(ok.sum()), R=Rk.tolist(), e_h=eh.tolist(), h_obs=hobs.tolist(), s_obs=sobs.tolist(), inc=f["inc"], resolved=ok.tolist(), halo_rc=info)
        for ft in ("canonical", "alt"):
            gg[ft] = dict(Delta_A=tab[ft]["A"]["Delta"], Delta_B=tab[ft]["B"]["Delta"], chi2_A=tab[ft]["A"]["chi2"],
                          chi2_B=tab[ft]["B"]["chi2"], h_pred_A=tab[ft]["A"]["h_pred"], **words_from(tab[ft]["A"]["Delta"], tab[ft]["B"]["Delta"]))
        if not mutate:                                                       # C4 mock grading (canonical, reading A)
            for P in ("A", "H"):
                pl = json.load(open(os.path.join(cache, "kz", f"{g}_planted_{P}.json"))); hp = np.array(pl["h"])
                F = K.fields(q, hfun(Rk, hp), foots=("canonical",))
                kzs, _ = K.model_kzs(q, F, ("canonical",))
                for j in range(6):
                    m = load_fit(cache, f"mock{P}{j}", g)
                    eh_m = m["h"] * r["scat_h"]; es_m = m["s"] * r["scat_s"]
                    mocks[P][j][g] = {"canonical": {"A": dict(Delta=K.grade(kzs, Rk[ok], m["h"][ok], m["s"][ok], eh_m[ok], es_m[ok], "canonical")["A"]["Delta"])}}
    for ft in ("canonical", "alt"):
        SA = sample_word(per_gal, ft, "A"); SB = sample_word(per_gal, ft, "B")
        rep["sample_" + ft] = dict(S_A=SA, S_B=SB, **words_from(SA, SB))
    if not mutate:
        c4 = {}
        for P, want in (("A", "AQUAL PREFERRED"), ("H", "HALO PREFERRED")):
            ws = []
            for j in range(6):
                S = sample_word(mocks[P][j], "canonical", "A")
                ws.append(K.word(min(S.values()), min(v for n, v in S.items() if n.endswith("q1.0"))))
            c4[P] = dict(words=ws, n_ok=sum(1 for w in ws if w == want), ok=sum(1 for w in ws if w == want) >= 4)
        rep["C4"] = c4
        if not (c4["A"]["ok"] and c4["H"]["ok"]):
            rep["word"] = "NOT EVALUABLE (NO POWER: C4 known-answer mocks not recovered)"
    return rep


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("task"); ap.add_argument("--cache", required=True)
    ap.add_argument("--mutate", action="store_true")
    a = ap.parse_args()
    if a.task == "plant":
        plant(a.cache)
    elif a.task == "grade":
        rep = grade_all(a.cache, a.mutate)
        name = "vkz2s2_grade_MUTATE.json" if a.mutate else "vkz2s2_grade.json"
        json.dump(rep, open(os.path.join(HERE, name), "w"), indent=1, default=float)
        print(json.dumps({k: v for k, v in rep.items() if k != "galaxies"}, indent=1, default=float))

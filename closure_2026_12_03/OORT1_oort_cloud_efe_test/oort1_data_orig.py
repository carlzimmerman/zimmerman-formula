#!/usr/bin/env python3
"""OORT1 Amendment A1: the frozen test on the original-orbit catalogue J/MNRAS/472/4634 (tables A1, C1).

Untrusted input: tab-separated text parsed with str.split only (python3 -I); nothing in it is executed. Both files'
sha256 must equal FETCH_LOG.md (sha256-a1, sha256-c1) or the run refuses; a one-character mutation must be refused.

Usage: oort1_data_orig.py DIR_WITH_TABLES [--twin-mutate]
"""
import os, sys, re, json, hashlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_common as C
import oort1_stats as S

GOOD = {"1a+", "1a", "1b", "2a"}


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def logged(tag):
    m = re.search(tag + r"\s+([0-9a-f]{64})", open(os.path.join(HERE, "FETCH_LOG.md")).read())
    return m.group(1) if m else None


def read_tsv(path):
    rows = [l.rstrip("\n") for l in open(path, encoding="utf-8", errors="replace") if l.strip() and not l.startswith("#")]
    head = [h.strip() for h in rows[0].split("\t")]
    data = [[c.strip() for c in r.split("\t")] for r in rows[3:]]       # skip units and dashes lines
    return [dict(zip(head, r)) for r in data if len(r) == len(head)]


def f(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def sample(A1, C1, inva_lo=-200.0, inva_hi=100.0, classes=GOOD):
    qual = {}
    for r in A1:
        qual.setdefault(r["Desig"], r["Qlnew"])
    seen, out = set(), []
    for r in C1:
        d = r["Desig"]
        if d in seen:
            continue
        seen.add(d)
        ia = f(r["1/a"])
        if not (inva_lo <= ia < inva_hi):
            continue
        if classes is not None and qual.get(d, "") not in classes:
            continue
        out.append((d, f(r["i"]), f(r["Long"]), f(r["Arg"]), ia, qual.get(d, "")))
    return out


def aph_of(rows):
    i = np.array([r[1] for r in rows]); O = np.array([r[2] for r in rows]); w = np.array([r[3] for r in rows])
    p1 = C.perihelion_dir_ecl(i, O, w)
    p2 = C.perihelion_dir_ecl_rot(i, O, w)
    dmax = float(np.abs(p1 - p2).max())
    assert dmax < 1e-12, "direction paths disagree"
    return -np.einsum("ij,kj->ik", p1, C.R_ECL2GAL), dmax


def main(d, mutate=False):
    pa, pc = os.path.join(d, "tablea1.tsv"), os.path.join(d, "tablec1.tsv")
    if mutate:
        raw = open(pc, "rb").read()
        k = raw.find(b"\t 0.9998")
        raw = raw[:k + 6] + (b"7" if raw[k + 6:k + 7] != b"7" else b"6") + raw[k + 7:]
        tmp = os.path.join(d, "mutated_copy.tsv")
        open(tmp, "wb").write(raw)
        ok = sha256(tmp) == logged("sha256-c1")
        os.remove(tmp)
        print(f"TWIN mutated orbit (one digit of one original eccentricity): sha256 matches log? {ok} -> "
              f"{'FAIL (not caught)' if ok else 'PASS (caught; run refused)'}")
        return
    for p, tag in ((pa, "sha256-a1"), (pc, "sha256-c1")):
        if sha256(p) != logged(tag):
            sys.exit(f"REFUSED: {os.path.basename(p)} sha256 does not match FETCH_LOG.md")
    A1, C1 = read_tsv(pa), read_tsv(pc)
    tpl = {k: S.load_template(os.path.join(HERE, "runs", fn), k) for k, fn in
           [("newton", "tpl_newton.npz"), ("U_can", "tpl_unscreened_canonical.npz"), ("U_alt", "tpl_unscreened_alt.npz"),
            ("S_can", "tpl_slight_canonical.npz"), ("S_alt", "tpl_slight_alt.npz")]}
    rng = np.random.default_rng(20261204)
    res = {"rows_A1": len(A1), "rows_C1": len(C1), "unique_C1": len({r["Desig"] for r in C1}),
           "quality_counts": {q: sum(1 for r in A1 if r["Qlnew"] == q) for q in sorted({r["Qlnew"] for r in A1})},
           "inva_quantiles_1e6": np.percentile([f(r["1/a"]) for r in C1], [0, 5, 25, 50, 75, 95, 100]).round(2).tolist()}

    def evaluate(rows, label, with_power):
        aph, dmax = aph_of(rows)
        N = len(aph)
        V, s_iso, s = S.V_stat(aph)
        VN = S.V_pred(tpl["newton"], aph)
        pr = {k: float(S.V_pred(t, aph)) for k, t in tpl.items()}
        out = dict(N=N, V=float(V), sigma=float(s), V_newton=float(VN), newton_band=[float(0.6 * VN), float(VN)],
                   predictions=pr, direction_two_path_maxdiff=dmax)
        if with_power:
            pw = {}
            for fo, U in (("canonical", "U_can"), ("alt", "U_alt")):
                s3 = []
                for _ in range(1000):
                    a = S.mock(tpl[U], N, rng)
                    Vm, _, se = S.V_stat(a)
                    s3.append((Vm - 0.6 * S.V_pred(tpl["newton"], a)) / se <= -3)
                pw[fo] = float(np.mean(s3))
            out["power_seen3"] = pw
        ws = {}
        for fo, U, Sl in (("canonical", "U_can", "S_can"), ("alt", "U_alt", "S_alt")):
            ok = out.get("power_seen3", {fo: 1.0})[fo] >= 0.5
            wd, dU, dNlo, dNhi = S.word(V, s, VN, pr[U], power_ok=ok)
            ws[fo] = dict(word=wd if with_power else "(sensitivity, no word)", d_unscreened=float(dU),
                          d_newton_floor=float(dNlo), d_newton_formB=float(dNhi), d_slight=float((V - pr[Sl]) / s))
        out["readings"] = ws
        eh, es = S.eta_fit(aph, tpl["newton"])
        out["eta"] = [float(eh), float(es)]
        print(f"[{label}] N={N} V={V:+.4f}+-{s:.4f} V_N={VN:+.4f} (floor {0.6*VN:+.4f}) V_U={pr['U_can']:+.4f}/{pr['U_alt']:+.4f} "
              f"V_S={pr['S_can']:+.4f}/{pr['S_alt']:+.4f} eta={eh:+.2f}+-{es:.2f} "
              + " ".join(f"{fo}: dU {w['d_unscreened']:+.2f} dNlo {w['d_newton_floor']:+.2f} dN {w['d_newton_formB']:+.2f} dS {w['d_slight']:+.2f}" for fo, w in ws.items())
              + (f" power {out['power_seen3']}" if with_power else ""))
        return out, aph

    prim, aph = evaluate(sample(A1, C1), "PRIMARY 1/a [-200,100) classes 1a+,1a,1b,2a", True)
    res["primary"] = prim
    res["sensitivity"] = {}
    for lab, kw in (("all classes", dict(classes=None)), ("classes 1a+/1a", dict(classes={"1a+", "1a"})),
                    ("strict spike 1/a [0,50) classes good", dict(inva_lo=0.0, inva_hi=50.0)),
                    ("strict spike 1/a [0,50) all classes", dict(inva_lo=0.0, inva_hi=50.0, classes=None)),
                    ("1/a [0,100) good", dict(inva_lo=0.0))):
        rows = sample(A1, C1, **kw)
        if len(rows) >= 10:
            res["sensitivity"][lab], _ = evaluate(rows, lab, False)
    N = prim["N"]
    # twins and confounders at this N (as frozen in oort1_forecast.py, 500 mocks each)
    tw = {}
    def mocks(src, c=0.0, strength=1.0, gc=0.0, ref="U_can", n=500):
        out = []
        for _ in range(n):
            a = S.mock(tpl[src], N, rng, c=c, strength=strength, gc_frac=gc, gc_pole=(135.0, 30.0))
            V, _, se = S.V_stat(a)
            out.append(S.word(V, se, S.V_pred(tpl["newton"], a), S.V_pred(tpl[ref], a)))
        return out
    AP = "ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW"
    r = mocks("U_can"); tw["T1_unscreened_recovered"] = float(np.mean([abs(x[1]) <= 2 for x in r]))
    r = mocks("newton", c=0.2); tw["T1b_newton_recovered"] = float(np.mean([(x[2] >= -2) and (x[3] <= 2) for x in r]))
    r = mocks("newton", strength=2.5); tw["T2_newton_strong_selection_not_AP"] = float(np.mean([x[0] != AP for x in r]))
    tw["T2b_within2_of_VN"] = float(np.mean([abs(x[3]) <= 2 for x in r]))
    r = mocks("newton", gc=0.3); tw["T3_great_circle_not_AP"] = float(np.mean([x[0] != AP for x in r]))
    for c in (0.1, 0.4, 1.0):
        r = mocks("newton", c=c)
        tw[f"conf_newton_c{c}_seen3_below_floor"] = float(np.mean([x[2] <= -3 for x in r]))
        tw[f"conf_newton_c{c}_seen2_below_floor"] = float(np.mean([x[2] <= -2 for x in r]))
    res["twins_at_N"] = tw
    print("twins at N:", json.dumps(tw))
    G, sG = S.G_stat(aph)
    res["info_G"] = [float(G), float(sG)]
    l, b = C.lb_of(aph)
    res["info_abs_sinb_counts"] = np.histogram(np.abs(np.sin(np.radians(b))), bins=6, range=(0, 1))[0].tolist()
    print("info G", res["info_G"], "|sin b| counts", res["info_abs_sinb_counts"])
    json.dump(res, open(os.path.join(HERE, "oort1_data_orig_result.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], mutate="--twin-mutate" in sys.argv)

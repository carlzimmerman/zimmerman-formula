#!/usr/bin/env python3
"""OORT1 Amendments A2 + A3: the frozen test on the CODE catalogue (Krolikowska and Dybczynski), plain-text export only.

Reads ONLY: the CODE plain-text export (original stage, preferred solutions; sha256-checked, tag sha256-code-txt), the
2017 catalogue J/MNRAS/472/4634 already held (the 87 of the A1 look; frame gate) and the JPL SBDB table already held (the
81 of the first look; one sensitivity row). The HTML result page is never read (A3 section 1). Untrusted input: parsed
with str.split only; nothing executed.

Rules (A2 section 1 with A3): one preferred row per comet (the export is preferred-only), fragments once, original 1/a
in [-200, +100) x 1e-6 au^-1, no q cut in the primary, quality Q-D: drecip(a) <= 20 (1e-6 au^-1). Frame gate (A3
section 3) re-run first; a failure stops the run. Control: same rules, original 1/a >= +100; B = max(0, V_ctrl + 2
sigma_ctrl) if N_ctrl >= 30. Words: frozen gate, then the A2 section 5 rule (oort1_a2_lib.word_a2), per footing.

Usage: oort1_data_code.py CODE_TXT KD2017_DIR JPL_JSON [--twin-mutate]
"""
import os, sys, re, json, ast
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_common as C
import oort1_stats as S
import oort1_a2_lib as L
import oort1_code_frame_check as F

INVA_LO, INVA_HI = -200.0, 100.0
Q_SPLIT, SIG_MAX, N_CTRL_MIN = 3.35, 20.0, 30


def lib_identical():
    a = open(os.path.join(HERE, "oort1_a2_forecast.py")).read()
    b = open(os.path.join(HERE, "oort1_a2_lib.py")).read()
    fa = {n.name: ast.get_source_segment(a, n) for n in ast.parse(a).body if isinstance(n, ast.FunctionDef)}
    fb_ = {n.name: ast.get_source_segment(b, n) for n in ast.parse(b).body if isinstance(n, ast.FunctionDef)}
    return all(fa.get(k) is not None and fa.get(k) == fb_.get(k) for k in ("select_ds", "mock_ds", "bound_B", "word_a2"))


def fragments_once(rows):
    groups = {}
    for r in rows:
        groups.setdefault(F.base_of(r["n"]), []).append(r)
    out, dropped = [], []
    for b, g in groups.items():
        g = sorted(g, key=lambda r: (r["n"] != b, r["n"]))
        out.append(g[0]); dropped += [r["n"] for r in g[1:]]
    return out, dropped


def select(rows, lo=INVA_LO, hi=INVA_HI, qmin=None, quality=True):
    return [r for r in rows if lo <= r["inva"] < hi and (qmin is None or r["q"] >= qmin)
            and (not quality or r["dinva"] <= SIG_MAX)]


def in_set(n, s):
    return F.match(n, s) is not None


def jpl81(path):
    import oort1_data as DJ
    if DJ.sha256(path) != DJ.logged_sha():
        sys.exit("REFUSED: JPL table sha256 does not match FETCH_LOG.md")
    recs = DJ.parse(path)
    A = {k: np.array([r[k] for r in recs]) for k in ("epoch", "e", "q", "i", "om", "w", "tp", "arc", "cc")}
    pref = np.array([r["prefix"] for r in recs]); names = np.array([r["pdes"] for r in recs])
    frag = np.array([bool(re.search(r"-[A-Z]+$", n)) for n in names])
    m = (pref == "C") & ~frag & np.isfinite(A["e"]) & np.isfinite(A["q"]) & np.isfinite(A["tp"]) & np.isfinite(A["epoch"])
    m &= (A["e"] >= DJ.E_MIN) & (A["q"] >= DJ.Q_MIN) & (np.nan_to_num(A["arc"], nan=0.0) >= DJ.ARC_MIN)
    m &= ~(np.nan_to_num(A["cc"], nan=0.0) > DJ.CC_MAX)
    idx = np.nonzero(m)[0]
    xe, ve, fail = DJ.state_at_epoch(A["q"][idx], A["e"][idx], A["i"][idx], A["om"][idx], A["w"][idx], A["tp"][idx], A["epoch"][idx])
    ib, _ = DJ.bary_inva(xe, ve, A["epoch"][idx])
    keep = (~fail) & (ib >= DJ.INVA_LO) & (ib < DJ.INVA_HI)
    return {F.norm("C/" + n) for n in names[idx[keep]]}


def aph_of(rows):
    i = np.array([r["i"] for r in rows]); O = np.array([r["Om"] for r in rows]); w = np.array([r["w"] for r in rows])
    p1 = C.perihelion_dir_ecl(i, O, w); p2 = C.perihelion_dir_ecl_rot(i, O, w)
    dmax = float(np.abs(p1 - p2).max())
    assert dmax < 1e-12, "direction paths disagree"
    return -np.einsum("ij,kj->ik", p1, C.R_ECL2GAL), dmax


def power(N, U, tpl):
    rng = np.random.default_rng(20261204)
    s3 = []
    for _ in range(1000):
        a = S.mock(tpl[U], N, rng)
        Vm, _, se = S.V_stat(a)
        s3.append((Vm - (1 - S.C_MAX) * S.V_pred(tpl["newton"], a)) / se <= -3)
    return float(np.mean(s3))


def reading(rows, tpl, B, with_word, label):
    aph, dmax = aph_of(rows)
    N = len(aph)
    V, _, s = S.V_stat(aph)
    VN = float(S.V_pred(tpl["newton"], aph))
    pr = {k: float(S.V_pred(t, aph)) for k, t in tpl.items()}
    out = dict(N=N, V=float(V), sigma=float(s), V_newton_formB=VN, newton_floor=(1 - S.C_MAX) * VN, predictions=pr, B=B,
               V_minus_B=(float(V - B) if B is not None else None), two_path_maxdiff=dmax)
    eh, es = S.eta_fit(aph, tpl["newton"])
    out["eta"] = [float(eh), float(es)]
    per = {}
    for fo, U, Sl in (("canonical", "U_can", "S_can"), ("alt", "U_alt", "S_alt")):
        d = {}
        for tag, v in (("V", V),) + ((("V-B", V - B),) if B is not None else ()):
            d[tag] = dict(d_newton_formB=float((v - VN) / s), d_newton_floor=float((v - (1 - S.C_MAX) * VN) / s),
                          d_unscreened=float((v - pr[U]) / s), d_slight=float((v - pr[Sl]) / s))
        if with_word:
            pw = power(N, U, tpl)
            d["power_seen3"] = pw
            d["word"] = "NO POWER" if pw < 0.5 else L.word_a2(V, s, VN, pr[U], B)[0]
            d["frozen_word_on_V_alone_for_information"] = S.word(V, s, VN, pr[U], power_ok=pw >= 0.5)[0]
        per[fo] = d
    out["footings"] = per
    print(f"[{label}] N={N} V={V:+.4f}+-{s:.4f} V_N={VN:+.4f} floor={(1 - S.C_MAX) * VN:+.4f} "
          f"V_U={pr['U_can']:+.4f}/{pr['U_alt']:+.4f} V_S={pr['S_can']:+.4f}/{pr['S_alt']:+.4f} B={B} "
          f"eta={eh:+.2f}+-{es:.2f}")
    for fo, d in per.items():
        print(f"    {fo}: " + json.dumps(d))
    return out, aph


def twins(N, n_ctrl, tpl):
    rng = np.random.default_rng(20261208)
    tw = {}

    def mocks(src, c=0.0, strength=1.0, gc=0.0, ref="U_can", n=500):
        out = []
        for _ in range(n):
            a = S.mock(tpl[src], N, rng, c=c, strength=strength, gc_frac=gc, gc_pole=(135.0, 30.0))
            V, _, se = S.V_stat(a)
            out.append(S.word(V, se, S.V_pred(tpl["newton"], a), S.V_pred(tpl[ref], a)))
        return out
    r = mocks("U_can"); tw["T1_unscreened_recovered"] = float(np.mean([abs(x[1]) <= 2 for x in r]))
    r = mocks("newton", c=0.2); tw["T1b_newton_recovered"] = float(np.mean([(x[2] >= -2) and (x[3] <= 2) for x in r]))
    r = mocks("newton", strength=2.5); tw["T2_newton_strong_selection_not_AP"] = float(np.mean([x[0] != L.AP for x in r]))
    tw["T2b_within2_of_VN"] = float(np.mean([abs(x[3]) <= 2 for x in r]))
    r = mocks("newton", gc=0.3); tw["T3_great_circle_not_AP"] = float(np.mean([x[0] != L.AP for x in r]))
    t5, allpass = [], True
    cases = (("newton", "U_can", 0.0), ("newton", "U_can", 0.2), ("U_can", "U_can", 0.0), ("U_alt", "U_alt", 0.0))
    for kind, k, plane in (("T5a", 1.0, 0.0), ("T5a", 2.0, 0.0), ("T5b", 1.0, 0.3), ("T5b", 1.0, 0.6)):
        for src, ref, c in cases:
            raw, a2 = [], []
            for _ in range(500):
                a = L.mock_ds(tpl[src], N, rng, k, plane, c)
                V, _, se = S.V_stat(a)
                VN, VU = S.V_pred(tpl["newton"], a), S.V_pred(tpl[ref], a)
                raw.append(S.word(V, se, VN, VU))
                if kind == "T5b":
                    B = L.bound_B(rng, k, plane, n_ctrl) if n_ctrl >= N_CTRL_MIN else None
                    a2.append(L.word_a2(V, se, VN, VU, B)[0])
            wd = np.array([x[0] for x in raw])
            rec = dict(kind=kind, k=k, plane=plane, truth=src, c=c, AP=float(np.mean(wd == L.AP)), NN=float(np.mean(wd == L.NN)),
                       within2_VN=float(np.mean([abs(x[3]) <= 2 for x in raw])),
                       absdU_le2=float(np.mean([abs(x[1]) <= 2 for x in raw])))
            if kind == "T5a":
                ok = (rec["AP"] <= 0.05 and (c > 0 or rec["within2_VN"] >= 0.90)) if src == "newton" else \
                     (rec["NN"] <= 0.05 and rec["absdU_le2"] >= 0.90)
            else:
                a2 = np.array(a2)
                rec.update(A2_AP=float(np.mean(a2 == L.AP)), A2_NN=float(np.mean(a2 == L.NN)), A2_SD=float(np.mean(a2 == L.SD)))
                ok = rec["A2_AP"] <= 0.05 if src == "newton" else (rec["A2_NN"] + rec["A2_SD"]) <= 0.05
            rec["pass"] = bool(ok); allpass &= bool(ok)
            t5.append(rec)
    tw["T5"] = t5; tw["T5_all_pass"] = allpass
    return tw


def main(ptx, kd, jp, mutate=False):
    if mutate:
        raw = open(ptx, "rb").read()
        k = raw.find(b" 0.9999")
        raw = raw[:k + 6] + (b"7" if raw[k + 6:k + 7] != b"7" else b"6") + raw[k + 7:]
        tmp = os.path.join(HERE, "mutated_copy_code.txt")
        open(tmp, "wb").write(raw)
        ok = F.sha256(tmp) == F.logged("sha256-code-txt")
        os.remove(tmp)
        print(f"TWIN T4 (one digit of one original eccentricity mutated in a copy): sha256 matches log? {ok} -> "
              f"{'FAIL (not caught)' if ok else 'PASS (caught; run refused)'}")
        return
    if not lib_identical():
        sys.exit("REFUSED: oort1_a2_lib.py functions differ from oort1_a2_forecast.py")
    rows0, bad = F.read_txt(ptx)                       # sha256-checked inside
    the87, orb = F.kd2017(kd)
    fc = F.frame_check(rows0, orb, the87)
    print("frame gate (A3):", json.dumps({k: v for k, v in fc.items() if k != "info_of_87_not_in_export"}))
    if not fc["PASS"]:
        sys.exit("STOP: frame check failed; no V, no word")
    rows, dropped = fragments_once(rows0)
    j81 = jpl81(jp)
    s87 = set(the87)
    res = {"frame_check": fc, "rows_parsed": len(rows0), "rows_unparsed": len(bad), "fragments_dropped": dropped,
           "comets": len(rows)}
    res["counts"] = {"comets after fragment rule": len(rows),
                     "original 1/a in [-200, +100)": len(select(rows, quality=False)),
                     "and drecip(a) <= 20 (primary)": len(select(rows))}
    kept = select(rows)
    ctrl = [r for r in rows if r["inva"] >= INVA_HI and r["dinva"] <= SIG_MAX]
    res["counts"]["control: 1/a >= +100 and drecip(a) <= 20"] = len(ctrl)
    res["counts"]["of the 87 among kept"] = sum(1 for r in kept if in_set(r["n"], s87))
    res["inva_quantiles_kept"] = np.percentile([r["inva"] for r in kept], [0, 5, 25, 50, 75, 95, 100]).round(2).tolist()
    res["q_quantiles_kept"] = np.percentile([r["q"] for r in kept], [0, 25, 50, 75, 100]).round(3).tolist()
    print("counts", json.dumps(res["counts"]), "fragments dropped", dropped)
    tpl = {k: S.load_template(os.path.join(HERE, "runs", fn), k) for k, fn in
           [("newton", "tpl_newton.npz"), ("U_can", "tpl_unscreened_canonical.npz"), ("U_alt", "tpl_unscreened_alt.npz"),
            ("S_can", "tpl_slight_canonical.npz"), ("S_alt", "tpl_slight_alt.npz")]}
    B = None
    if len(ctrl) >= N_CTRL_MIN:
        ac, _ = aph_of(ctrl)
        Vc, _, sc = S.V_stat(ac)
        B = max(0.0, float(Vc + 2 * sc))
        res["control"] = dict(N=len(ctrl), V_ctrl=float(Vc), sigma_ctrl=float(sc), B=B)
    else:
        res["control"] = dict(N=len(ctrl), B=None)
    print("control", json.dumps(res["control"]))
    res["primary"], aph = reading(kept, tpl, B, True, "PRIMARY all q, 1/a [-200,100), drecip(a) <= 20")
    sec = [r for r in kept if not in_set(r["n"], s87)]
    res["second_not_in_87"], _ = reading(sec, tpl, B, True, "SECOND not among the 87")
    res["sensitivity"] = {}
    for lab, rr in (("q >= 3.35 au", select(rows, qmin=Q_SPLIT)),
                    ("strict spike 1/a [0,50)", select(rows, lo=0.0, hi=50.0)),
                    ("no uncertainty cut", select(rows, quality=False)),
                    ("in neither earlier look", [r for r in kept if not in_set(r["n"], s87) and not in_set(r["n"], j81)])):
        res["sensitivity"][lab], _ = reading(rr, tpl, B, False, "sensitivity: " + lab)
    tw = twins(len(kept), len(ctrl), tpl)
    res["twins_at_N"] = tw
    print("twins at kept N", len(kept), "control", len(ctrl), json.dumps({k: v for k, v in tw.items() if k != "T5"}))
    for t in tw["T5"]:
        print("   ", json.dumps(t))
    G, sG = S.G_stat(aph)
    res["info_G"] = [float(G), float(sG)]
    l, b = C.lb_of(aph)
    res["info_abs_sinb_counts"] = np.histogram(np.abs(np.sin(np.radians(b))), bins=6, range=(0, 1))[0].tolist()
    print("info G", res["info_G"], "|sin b| counts", res["info_abs_sinb_counts"])
    json.dump(res, open(os.path.join(HERE, "oort1_data_code_result.json"), "w"), indent=1)
    print("wrote oort1_data_code_result.json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], mutate="--twin-mutate" in sys.argv)

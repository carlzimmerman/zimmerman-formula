#!/usr/bin/env python3
"""G12 rule: applies CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md (425ad577a1) to Gaia DR4 measurements of the Milky Way's circular speed.
  python3 -B g12_rule.py              today's published measurements, then the planted checks
  python3 -B g12_rule.py NEW.json ..  the same with new measurement files (MWB1's format) added
Each file carries a block "g12": {"ours": bool, "correlation": "covariance" | "samples" | "independent bins" | null, "common errors": bool, "cov": optional matrix (km/s)^2 without the common error}.
Slopes taken from a curve follow the curve's own condition, as in MCC1. Both scorers unedited. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import copy, json, os, sys, time
import numpy as np
import mgr1_core as C
S, H, LF, MW, FT = C.S, C.H, C.LF, C.MW, C.FT; HPP, A_ = "PREDICTED HALO PREFERRED", lambda x: np.array(x, float); J = lambda *p: json.load(open(C.P(*p))); WC = "whole curve"
def cov_of(a, V):                                # data covariance: the published one (or independent bins) plus the common error of the whole curve
    c = a["curve"]; g = a["g12"].get("cov"); n = c.get("norm_frac", 0.) * V; return (np.diag(A_(c["sigma_stat"]) ** 2) if g is None else A_(g)) + np.outer(n, n)
def full(a, f, V=None):                          # LFL1's and MWB1's whole-curve labels with a covariance, at the paper's R0 and at the gate's four
    V = A_(a["curve"]["V"]) if V is None else V; R = A_(a["curve"]["R"]); q = [C.compare(f, R * 8.122 / r0, V, cov_of(a, V)) for r0 in (a["R0_kpc"], *MW.R0_SET)]; same = lambda k: len({x[k] for x in q}) == 1
    return dict(delta=q[0]["delta"], pF=q[0]["pF"], label=q[0]["label"] if same("label") else "LEVEL (R0 dependent)", mwb1=q[0]["mwb1"] if same("mwb1") else "NOT DIAGNOSTIC (R0 dependent)")
def against(mw, lf): return "EXCLUDED" in (mw or "") or lf == HPP
def could_fail(a, f):                            # the line of MGR1's T2: the lowest gap with a predicted halo as the noise-free truth
    R = A_(a["curve"]["R"]) * 8.122 / a["R0_kpc"]; return min(C.compare(f, R, V, cov_of(a, V))["delta"] for V in (H.curve(str(i), f, R)[100] for i in range(len(LF.MASSES))))
def once(fn):                                    # a measurement is scored once per run, whatever list it is in
    seen = {}
    def g(a, *f):
        k = (json.dumps(a, sort_keys=True, default=float), *f)
        if k not in seen: seen[k] = fn(a, *f)
        return seen[k]
    g.seen = seen; return g
@once
def gate(a):                                     # labels of both scorers; a file with single radii only goes through LFL1's own scalar rule, as in mgr1.py
    if "curve" in a: l, m = C.gate(a); return {f: (l[f]["labels"], m[f]["labels"], l[f]["detail"]["delta"]) for f in FT}
    m, o = MW.score_analysis(S, a), {}
    for f in FT:
        lf = {}
        for q, v in a["scalars"].items():
            if q in dict(LF.SCAL): s = float(np.hypot(v["sigma_stat"], v.get("sigma_sys", 0.))); lf[q] = LF.scalar_label(MW.dist(v["value"], s, *S.band("RMv", f, q)[:2]), MW.dist(v["value"], s, *H.band(dict(LF.SCAL)[q])))
        o[f] = (lf, m[f]["labels"], None)
    return o
@once
def votes(a, f):                                 # row -> [vote, reason]; vote: "against", "not against" or None
    g = a["g12"]; out = {}
    if g["ours"]: return {}
    lf, mw, gap = gate(a)[f]
    for r in sorted((set(mw) | set(lf)) - {"P2_vector", "vector"}):
        if not r.startswith(("P2", "P5")): continue
        if "slope" in r and "curve" in a and not g["correlation"]: out[r] = [None, "slope of a curve whose correlations are not known"]; continue
        out[r] = ["against" if against(mw.get(r), lf.get(r)) else "not against", f"{mw.get(r)} | {lf.get(r)}"]
    if "curve" in a:
        if not g["correlation"]: out[WC] = [None, "correlation between its points not known"]
        elif not g["common errors"]: out[WC] = [None, "common errors not stated"]
        else:
            q = full(a, f) if g.get("cov") is not None else dict(delta=gap, label=lf["vector"], mwb1=mw["P2_vector"]); bad = against(q["mwb1"], q["label"]); p = could_fail(a, f)
            out[WC] = ["against", f"gap {q['delta']:+.1f}, {q['label']}"] if bad else ["not against", f"gap {q['delta']:+.1f}; a halo could have given {p:+.1f}"] if p <= -LF.GAP else [None, f"gap {q['delta']:+.1f}, but it could not have failed (lowest gap for a halo {p:+.1f})"]
    return out
def word(A, f):
    rows = {}
    for a in A:
        for r, v in votes(a, f).items(): rows.setdefault(r, []).append((a["id"], *v))
    cast = {r: [x[1] for x in v if x[1]] for r, v in rows.items()}; bad = [r for r, v in cast.items() if v and all(x == "against" for x in v)]; some = any("against" in v for v in cast.values())
    return ("FAILS" if bad else "PASSES" if cast.get(WC) and not some else "NOT DECIDED"), rows
def old_word(A, f):                              # the rule before: ours included, a row fails only if all labels are the same, differing labels pass
    lab = {}
    for a in A:
        l, m, _ = gate(a)[f]
        for k, x in (("m", m), ("l", l)): [lab.setdefault((k, r), set()).add(v) for r, v in x.items() if k == "l" or r.startswith(("P2", "P5"))]
    return "FAILS" if any(len(v) == 1 and against(*((next(iter(v)), None) if k[0] == "m" else (None, next(iter(v))))) for k, v in lab.items()) else "PASSES"
def published():
    D = "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/"; M = "closure_2026_12_21/MCC1_monari_cepheid_curve/"; L = []
    for n, p, g in (("Monari, one radius", M + "mcc1_scalar_external.json", {}), ("Monari, curve", M + "mcc1_curve_external_sys3.json", {}), ("Dillamore", D + "mwb1_dillamore_2612.25297.json", {}), ("Khoperskov", D + "mwb1_khoperskov_2612.26826_primary.json", {})):
        a = J(p); a["id"] = n; a["g12"] = {"ours": False, "correlation": None, "common errors": n.startswith("Monari"), **g}
        if "scalars" in a: a["scalars"] = {q: v for q, v in a["scalars"].items() if q in ("P2_V20", "P2_Vc_R0")}
        L.append(a)
    return L
def plant(V, R, err, nf, name, **g): return dict(id=name, R0_kpc=8.122, gaia_release="DR4", published="2026-12-21", ref="planted", curve=dict(R=R.tolist(), V=V.tolist(), sigma_stat=(err * V).tolist(), norm_frac=nf, R_stretch_frac=0.), g12={"ours": False, "correlation": "independent bins", "common errors": True, **g})
if __name__ == "__main__":
    t0 = time.time(); LOG, BAD, O = [], [], {}
    def say(s=""): print(s, flush=True); LOG.append(s)
    def check(n, ok): say(f"  {'PASS' if ok else 'FAIL'}  {n}"); BAD.extend([] if ok else [n])
    PUB = published(); NEW = []
    for p in sys.argv[1:]: a = json.load(open(p)); assert "g12" in a, f"{p} has no g12 block"; NEW.append(a)
    say("G12 rule. Information; the card moves only by Carl's decision. kappa = 1/2, 5.41, L* FITTED; footings never pooled.\n\n== the published measurements" + (f" and {len(NEW)} new ==" if NEW else " =="))
    for f in FT:
        w, rows = word(PUB + NEW, f); O[f] = dict(word=w, rows=rows); say(f"  [{f}] **{w}**")
        for r, v in rows.items(): [say(f"      {r:<18} {i:<20} {x or 'no vote':<12} {y}") for i, x, y in v]
    # ---- planted checks
    T = {f: word(PUB, f) for f in FT}                          # the first check is about the four measurements of 21 December, whatever files are added
    say("\n== planted checks =="); SB = J("closure_2026_12_21", "MGR1_milky_way_gate_rescore", "mgr1_sb1_repaired_mwb1.json"); SB["g12"] = {"ours": True, "correlation": "independent bins", "common errors": True}; SB["id"] = "SB1 repaired"; R = A_(SB["curve"]["R"]) * 8.122 / 8.178; HV = lambda i, f: H.curve(str(i), f, R)[100]; FB = lambda f: S.curve("RMv", f, R)[100]
    check("today: NOT DECIDED on both footings; 20 kpc splits on canonical (Monari against, Dillamore not) and nobody is against on alt", all(T[f][0] == "NOT DECIDED" for f in FT) and {x[1] for x in T["canonical"][1]["P2_V20"]} == {"against", "not against"} and not any(x[1] == "against" for v in T["alt"][1].values() for x in v)) if not NEW else None
    for f, i in (("canonical", 3), ("alt", 0)):
        a = plant(HV(i, f), R, .03, .01, "planted halo"); w = word(PUB + [a], f)[0]; o = old_word(PUB + [SB, a], f); check(f"[{f}] a published curve that follows a halo (3 % per point, 1 % common): new rule {w}, old rule with our curve in the vote {o}", w == "FAILS" and o == "PASSES")
        a = plant(HV(i, f), R, .03, .01, "ours", ours=True); check(f"[{f}] the same curve made by us: {word(PUB + [a], f)[0]}", word(PUB + [a], f)[0] == "NOT DECIDED")
        a = plant(HV(i, f), R, .03, .01, "no correlations", correlation=None); q = votes(a, f)[WC]; check(f"[{f}] the same curve without its correlations: {q[1]}", q[0] is None)
        a = plant(FB(f), R, .03, .01, "planted form B"); check(f"[{f}] a published curve that follows form B: alone {word([a], f)[0]}, with today's list {word(PUB + [a], f)[0]}", word([a], f)[0] == "PASSES" and word(PUB + [a], f)[0] == ("NOT DECIDED" if f == "canonical" else "PASSES"))
        a = plant(FB(f), R, .03, .03, "weak"); q = votes(a, f)[WC]; check(f"[{f}] a weak published curve (3 % common): {q[1]}", q[0] is None and word([a], f)[0] == "NOT DECIDED")
        a = plant(HV(i, f), R, .03, .01, "cov"); b = copy.deepcopy(a); b["g12"]["cov"] = np.diag(A_(a["curve"]["sigma_stat"]) ** 2).tolist(); d1, d2 = C.gate(a)[0][f]["detail"]["delta"], full(b, f)["delta"]; check(f"[{f}] a covariance that is diagonal gives the scorer's own gap: {d1:+.4f} / {d2:+.4f}", abs(d1 - d2) < 1e-6)
    # ---- how much does Monari's missing covariance matter?
    say("\n== Monari's whole curve if neighbouring points are correlated as exp(-distance / L), with the paper's 3 km/s for streaming added (information) =="); M = PUB[1]; r_ = A_(M["curve"]["R"]); s_ = A_(M["curve"]["sigma_stat"]); O["Monari by correlation length"] = {}
    for L in (0, 1, 2, 3, 5, 8):
        K = np.eye(len(r_)) if L == 0 else np.exp(-np.abs(r_[:, None] - r_[None]) / L); b = copy.deepcopy(M); b["g12"].update(correlation="covariance", cov=(np.outer(s_, s_) * K).tolist()); q = {f: (full(b, f), votes(b, f)[WC]) for f in FT}; O["Monari by correlation length"][L] = {f: [q[f][0]["delta"], q[f][0]["label"], q[f][1][0]] for f in FT}
        say(f"  L {L} kpc: " + "   ".join(f"[{f}] gap {q[f][0]['delta']:+.1f}, {q[f][0]['label']}, vote: {q[f][1][0] or 'none'}" for f in FT))
    O["failed checks"] = BAD; say(f"\nfailed checks: {BAD or 'none'}; {time.time() - t0:.0f} s"); n = "g12_rule_new" if NEW else "g12_rule"; json.dump(O, open(os.path.join(C.HERE, n + ".json"), "w"), indent=1, default=float); open(os.path.join(C.HERE, n + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)

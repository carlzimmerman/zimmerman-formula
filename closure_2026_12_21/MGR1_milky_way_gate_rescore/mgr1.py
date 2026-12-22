#!/usr/bin/env python3
"""MGR1: gate G12 (Gaia DR4 Milky Way curve) re-scored with the repaired speeds (FROZEN_CRITERIA.md, 696d950ed4).
  python3 -B mgr1.py MGR1_SB1_STARS.npz        the star file of mgr1_prep.py, outside the repository; everything else is stored in the repository
kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing; the card moves only by Carl's decision."""
import json, math, os, sys, time
from multiprocessing import get_context
import numpy as np
import mgr1_core as C
sys.path.insert(0, C.P("closure_2026_12_21", "GAX1_giant_distances")); import gax1_core as GC, gax1 as X
from scipy.stats import norm
A_ = lambda x: np.array(x, float); LF, MW, S, H, FT = C.LF, C.MW, C.S, C.H, C.FT; IO, SO = X.IO, X.SO; G = json.load(open(C.P("closure_2026_12_21", "GAX1_giant_distances", "gax1.json"))); CL = {k: A_(v) for k, v in G["cells"].items()}; EX = json.load(open(C.P("closure_2026_12_21", "GAX1_giant_distances", "gax1_extra.json")))
HPP, EXC = "PREDICTED HALO PREFERRED", "EXCLUDED"
# ------------------------------------------------ T1: the gate's own curve
def file_of(c, cut=None):
    a, v = C.SM.build(c, "dr4", "-")
    for x in (a, v):
        x["id"] = x["id"].replace("SB1 self-built", "SB1 repaired by MGR1, self-built"); x["ref"] = "SB1 (this record), AMENDMENT_A2, repaired by MGR1"; x.pop("sb1_info"); x["published"] = "2026-12-21"
        if cut: k = A_(x["curve"]["R"]) <= cut; [x["curve"].__setitem__(q, A_(x["curve"][q])[k].tolist()) for q in ("R", "V", "sigma_stat")]
    return a, v
def published():                                 # the other qualifying analyses, by the files MCC1 and DR4LIT7 scored; curve rows only
    D = "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/"; out = {}
    for n, p in (("Monari", "closure_2026_12_21/MCC1_monari_cepheid_curve/mcc1_scalar_external.json"), ("Dillamore", D + "mwb1_dillamore_2612.25297.json"), ("Khoperskov", D + "mwb1_khoperskov_2612.26826_primary.json")):
        a = json.load(open(C.P(p))); a["scalars"] = {q: v for q, v in a["scalars"].items() if q in ("P2_V20", "P2_Vc_R0")}; m = MW.score_analysis(S, a); out[n] = {f: dict(MWB1=m[f]["labels"], LFL1={}, value=a["scalars"]) for f in FT}
        for f in FT:
            for q, v in a["scalars"].items(): s = math.hypot(v["sigma_stat"], v.get("sigma_sys", 0.)); r = dict(LF.SCAL)[q]; out[n][f]["LFL1"][q] = LF.scalar_label(MW.dist(v["value"], s, *S.band("RMv", f, q)[:2]), MW.dist(v["value"], s, *H.band(r)))
    return out
def common(rows, dep):                           # one label per row if all analyses agree, else analysis dependent
    out = {}
    for r in rows:
        for q, l in r.items(): out.setdefault(q, set()).add(l)
    return {q: (next(iter(l)) if len(l) == 1 else dep) for q, l in out.items()}
def word1(mw, lf): return "FAILS" if any(EXC in x for x in mw.values()) or any(x == HPP for x in lf.values()) else "PASSES"
def t1(a):                                       # (name, density slope or None, rmax of the <vR^2> fit, cut) -> labels, Delta, word
    nm, kw, rmax, cut, var = a; c, bt = C.sb1(Z, None if kw is None else C.step(**kw), rmax); A = file_of(c, cut)[1 if var else 0]; l, m = C.gate(A); o = {}
    for f in FT: lf, mw = common([l[f]["labels"]] + [p[f]["LFL1"] for p in PUB.values()], "LEVEL (analysis dependent)"), common([m[f]["labels"]] + [p[f]["MWB1"] for p in PUB.values()], "NOT DIAGNOSTIC (analysis dependent)"); d = l[f]["detail"]; o[f] = dict(word=word1(mw, lf), own_LFL1=l[f]["labels"], own_MWB1=m[f]["labels"], common_LFL1=lf, common_MWB1=mw, F=d["chi2_F"], s=d["s_F"], L=d["chi2_L"], delta=d["delta"], pF=d["p_F"], pL=d["p_L"], N=d["N"], best=d["best_mass"], curve=m[f]["detail"]["curve"], V20=d["scalars"].get("P2_V20"))
    return nm, dict(res=o, curve=c, file=A)
# ------------------------------------------------ T3: Cepheids and giants by ring, shared errors as a covariance
def rings(hw=30., io=IO, so=None, sun=True, drop=(), only=None):
    dx = np.where(GC.OUTR, io - IO, 0.)[:, None]; c, ex, pr, bg, ic = X.cells_in("canonical", dict(CL, V=CL["V"] + CL["slope"] * dx), X.SG["d"] + X.SG["o"] * (io - IO), so=so, hw=hw); V = c["E"] + GC.fb("canonical", c["R"]); v = c["C"][:, 1, 1]; rr = np.floor(c["R"]).astype(int); near = np.abs(np.degrees(c["th"])) < hw; row = []
    for t in (True, False):
        if only is not None and t != only: continue
        for r in GC.RG:
            q = (ic == t) & (rr == r) & near
            if not q.any() or r in drop: continue
            w = 1 / (v[q] + 9); m = lambda x: float(np.average(x[q], weights=w)); n = int(q.sum()); x2 = float(np.sum(w * (V[q] - m(V)) ** 2)) / max(n - 1, 1); row.append((t, int(r), n, m(c["R"]), m(V), math.sqrt(max(1, x2 if n > 1 else 1) / w.sum()), [pr[k] * m(ex[k][1]) for k in range(8) if k != 6]))
    D = A_([x[6] for x in row]); Vr, e = A_([x[4] for x in row]), A_([x[5] for x in row])
    if not sun: D = np.column_stack([D[:, 2:], .03 * Vr])
    return dict(ceph=np.array([x[0] for x in row]), ring=np.array([x[1] for x in row]), n=[x[2] for x in row], R=A_([x[3] for x in row]), V=Vr, e=e, D=D, C=np.diag(e ** 2) + D @ D.T)
def t3(d, extra=0., C_=None):                    # LFL1's and MWB1's label at every R0 of the gate's set
    Cv = (d["C"] if C_ is None else C_) + extra ** 2 * np.outer(d["ring"] >= 12, d["ring"] >= 12); o = {}
    for f in FT:
        q = [C.compare(f, d["R"] * 8.122 / r0, d["V"], Cv, d["ring"]) for r0 in MW.R0_SET]; a = q[0]; l = a["label"] if len({x["label"] for x in q}) == 1 else "LEVEL (R0 dependent)"; m = a["mwb1"] if len({x["mwb1"] for x in q}) == 1 else "NOT DIAGNOSTIC (R0 dependent)"; o[f] = dict(a, label=l, mwb1=m, deltas=[x["delta"] for x in q], word="WOULD FAIL" if l == HPP or EXC in m else "WOULD PASS")
    return o
def lane(a, b): return "G12 FAILS" if a == "FAILS" else ("G12 PASSES" if b == "WOULD PASS" else "G12 PASSES BY THE LETTER ONLY")
# ------------------------------------------------ checks (functions, so mgr1_bites.py can feed each one a planted fault)
def known(of, sb, d, nf=.03):                    # KA1 to KA5: (text, ok)
    fz = json.load(open(C.P("closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json"))); ff = json.load(open(C.P("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json"))); a, b = of["res"], sb["res"]; k = []
    k.append(("KA1 SB1's stored curve and its bootstrap band from the stars, exactly", all(np.array_equal(A_(of["curve"][q]), A_(fz[q])) for q in ("R", "vc", "lo", "hi"))))
    k.append((f"KA2 the official file, exactly, and its score: Delta {a['canonical']['delta']:+.3f} / {a['alt']['delta']:+.3f} (-0.475 / +0.227), all rows LEVEL and NOT DIAGNOSTIC", all(of["file"]["curve"][q] == ff["curve"][q] for q in ("R", "V", "sigma_stat")) and abs(a["canonical"]["delta"] + .475) < .001 and abs(a["alt"]["delta"] - .227) < .001 and all(set(a[f]["own_LFL1"].values()) == {"LEVEL"} and set(a[f]["own_MWB1"].values()) == {"NOT DIAGNOSTIC"} for f in FT)))
    k.append((f"KA3 release-day diagnostic: Delta {b['canonical']['delta']:+.2f} / {b['alt']['delta']:+.2f} (-0.73 / +0.30)", abs(b["canonical"]["delta"] + .73) < .01 and abs(b["alt"]["delta"] - .30) < .01))
    c = ff["curve"]; R_, V_, s_ = A_(c["R"]) * 8.122 / 8.178, A_(c["V"]), A_(c["sigma_stat"]); dv = max(abs(C.compare(f, R_, V_, np.diag(s_ ** 2) + np.outer(nf * V_, nf * V_))[q][0] - LF.one(S, H, ff, f, 8.178)[z]) for f in FT for q, z in (("F", "chi2_F"), ("NFW", "chi2_fitted_NFW_info"))); k.append((f"KA4 full-covariance score against LFL1's own: difference {dv:.1e}", dv < 1e-9))
    E = {f: d["V"] - GC.fb(f, d["R"]) for f in FT}; dr = []
    for r in EX["rings"]:
        for t, j in ((True, 1), (False, 4)): i = np.where((d["ceph"] == t) & (d["ring"] == r[0]))[0][0]; dr += [E["canonical"][i] - r[j], E["alt"][i] - r[j + 1]]
    k.append((f"KA5 ring speeds against GAX1's stored excesses (5 rings, 2 tracers, 2 footings): largest difference {np.abs(dr).max():.3f} km/s", len(dr) == 20 and np.abs(dr).max() < .1)); return k
def muts(v, pF, pL, full, bare, R):              # M1 to M4; v: speed at 15 kpc with the slope reversed, 3 kpc, repaired; pF, pL: the curves planted as form B (per footing) and as the 1.38e12 halo
    pl = lambda V: LF.score(S, H, dict(R0_kpc=8.122, curve=dict(R=R.tolist(), V=V.tolist(), sigma_stat=(.01 * V).tolist(), norm_frac=0.))); k = [(f"M1 speed at 15 kpc: {v[0]:.1f} with the slope reversed < {v[1]:.1f} with 3 kpc < {v[2]:.1f} repaired", v[0] < v[1] < v[2])]
    q = {f: pl(pF[f])[f]["labels"]["vector"] for f in FT}; k.append((f"M2 form B planted: {q['canonical']} / {q['alt']}", HPP not in q.values())); q = pl(pL)
    k.append((f"M3 the 1.38e12 halo planted: canonical {q['canonical']['labels']['vector']} (Delta {q['canonical']['detail']['delta']:+.1f}), alt {q['alt']['labels']['vector']} ({q['alt']['detail']['delta']:+.1f})", q["canonical"]["labels"]["vector"] == HPP))
    k.append((f"M4 without the shared errors chi2 of form B rises to {bare['canonical']['F'][0]:.1f} / {bare['alt']['F'][0]:.1f}", all(bare[f]["F"][0] > full[f]["F"][0] for f in FT))); return k
if __name__ == "__main__":
    t0 = time.time(); Z = dict(np.load(sys.argv[1])); PUB = published(); LOG, BAD, O = [], [], {}
    def say(s=""): print(s, flush=True); LOG.append(s)
    def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
    say("MGR1 gate G12 re-scored. Information; adopts nothing. kappa = 1/2, 5.41, L* FITTED; footings never pooled.")
    NOM = dict(o=IO); J1 = [("repaired", NOM, 34.5, None, 0), ("official", None, None, None, 0), ("random errors only", NOM, 34.5, None, 1), ("1/h 0.716", dict(o=IO - SO), 34.5, None, 0), ("1/h 0.986", dict(o=IO + SO), 34.5, None, 0), ("1/h 0.670 (GDL1)", dict(o=X.IOLD), 34.5, None, 0), ("1/h 0.627 (plain counts)", dict(o=EX["counts"]["all"]["inv"]), 34.5, None, 0),
        ("step at 11 kpc", dict(o=IO, rb=11.), 34.5, None, 0), ("step at 13 kpc", dict(o=IO, rb=13.), 34.5, None, 0), ("1/3 again beyond 18 kpc", dict(o=IO, end=18.), 34.5, None, 0), ("cut at 18 kpc", NOM, 34.5, 18., 0), ("stray bin kept", NOM, None, None, 0), ("only the stray bin repaired", None, 34.5, None, 0), ("M1 slope reversed", dict(o=-IO), 34.5, None, 0)]
    p = get_context("fork").Pool(3); W = p.imap_unordered(t1, J1, chunksize=1); p.close(); d = rings(); U = {"both": t3(d), "Cepheids": t3(rings(only=True)), "giants": t3(rings(only=False))}; XT = {x: t3(d, x) for x in (0, 2.5, 5, 7.5, 10)}; NS = t3(d, C_=np.diag(d["e"] ** 2))
    B3 = {"1/h centred on 0.670 +- 0.177": t3(rings(io=X.IOLD, so=.177)), "1/h centred on 0.627 +- 0.135": t3(rings(io=EX["counts"]["all"]["inv"])), "3 % common error instead of the Sun's": t3(rings(sun=False)), "ring 17 left out": t3(rings(drop=(17,))), "azimuth to 60 degrees": t3(rings(hw=60.))}; T = dict(W); p.join()
    say("\n== known answers =="); of = T["official"]; E = {f: d["V"] - GC.fb(f, d["R"]) for f in FT}; [check(*x) for x in known(of, T["only the stray bin repaired"], d)]
    # ---- T1
    rp = T["repaired"]; say(f"\n== T1 the gate by its own rule, on its own stars ==\n  1/h {1 / 3:.3f} inside 12 kpc, {IO:.3f} outside; scale of the in-out motions {rp['curve']['h_vR2']:.1f} kpc (official: infinite)"); say("  R (kpc)      " + " ".join(f"{x:6.1f}" for x in (8.2, 10.2, 12.2, 14.2, 16.2, 18.3, 20.2, 22.2)))
    for n, k in (("official", of), ("repaired", rp)): say(f"  {n:<12} " + " ".join(f"{np.interp(x, k['curve']['R'], k['curve']['vc']):6.1f}" for x in (8.2, 10.2, 12.2, 14.2, 16.2, 18.3, 20.2, 22.2)))
    for f in FT: say(f"  form B {f:<9}(s=1)" + " ".join(f"{S.curve('RMv', f, A_([x * 8.122 / 8.178]))[100][0]:6.1f}" for x in (8.2, 10.2, 12.2, 14.2, 16.2, 18.3, 20.2, 22.2)))
    say("\n  other analyses on the gate's list (MWB1 | LFL1):")
    for n, v in PUB.items(): say(f"    {n}: " + "; ".join(f"[{f}] " + ", ".join(f"{q} {v[f]['MWB1'][q]} | {v[f]['LFL1'][q]}" for q in v[f]["LFL1"]) for f in FT))
    MC = json.load(open(C.P("closure_2026_12_21/MCC1_monari_cepheid_curve/mcc1_curve_external.json"))); lm, mm = C.gate(MC); O["T1"] = {}
    for f in FT:
        r = rp["res"][f]; say(f"  [{f}] SB1 repaired, {r['N']} bins: chi2 form B {r['F']:.2f} (s {r['s']:.3f}), halos " + " / ".join(f"{x:.2f}" for x in r["L"]) + f"; **Delta {r['delta']:+.2f}**; p {r['pF']:.2g} / {r['pL']:.2g}; whole curve {r['own_LFL1']['vector']}"); say("      rows by MWB1: " + ", ".join(f"{k} {v}" for k, v in r["own_MWB1"].items())); say("      common labels: " + ", ".join(f"{k} {v}" for k, v in {**{"MWB1 " + k: v for k, v in r["common_MWB1"].items()}, **{"LFL1 " + k: v for k, v in r["common_LFL1"].items()}}.items() if "dependent" in v or EXC in v or v == HPP) + "; the rest NOT DIAGNOSTIC / LEVEL")
        sl = r["curve"].get("P2_slope_15_27.5"); so_ = of["res"][f]["curve"].get("P2_slope_15_27.5"); b = S.band("RMv", f, "P2_slope_15_27.5"); say(f"      slope 15-27.5 kpc {sl['value']:+.3f} +- {sl['sigma']:.3f} (official {so_['value']:+.3f} +- {so_['sigma']:.3f}), form B {b[0]:+.3f} to {b[1]:+.3f}; V(20) {r['V20']['value']:.1f} +- {r['V20']['sigma']:.1f}, form B {r['V20']['F_band'][0]:.1f} to {r['V20']['F_band'][1]:.1f}, halos {r['V20']['L_band'][0]:.1f} to {r['V20']['L_band'][1]:.1f}")
        w2 = word1(common([r["common_MWB1"], {"P2_vector": mm[f]["labels"]["P2_vector"]}], "NOT DIAGNOSTIC (analysis dependent)"), common([r["common_LFL1"], {"vector": lm[f]["labels"]["vector"]}], "LEVEL (analysis dependent)")); v = T["random errors only"]["res"][f]; O["T1"][f] = dict(r, if_monari_curve_counted=w2, monari_curve=[lm[f]["labels"]["vector"], mm[f]["labels"]["P2_vector"], lm[f]["detail"]["delta"]], random_only=dict(delta=v["delta"], own_LFL1=v["own_LFL1"], own_MWB1=v["own_MWB1"], pF=v["pF"], pL=v["pL"]))
        say(f"      **T1 [{f}]: {r['word']}**; with Monari's curve counted ({lm[f]['labels']['vector']}, Delta {lm[f]['detail']['delta']:+.1f}): {w2}; random errors only (no weight): Delta {v['delta']:+.2f}, {v['own_LFL1']['vector']}, MWB1 " + ", ".join(f"{k} {x}" for k, x in v["own_MWB1"].items() if x != "NOT DIAGNOSTIC"))
    # ---- T2
    say("\n== T2 could the gate have failed? The halos themselves put in place of the speeds, with the gate's error bars, no noise =="); cu = rp["file"]["curve"]; R = A_(cu["R"]); O["T2"] = {}
    for f in FT:
        dl = []
        for i in range(4): V = H.curve(str(i), f, R * 8.122 / 8.178)[100]; dl.append(LF.one(S, H, dict(R0_kpc=8.178, curve=dict(R=R.tolist(), V=V.tolist(), sigma_stat=cu["sigma_stat"], norm_frac=.03)), f, 8.178, lite=True)["delta"])
        w = "COULD HAVE FAILED" if min(dl) <= -LF.GAP else "COULD NOT FAIL"; pw = [float(norm.cdf((abs(x) - 9) / (2 * math.sqrt(max(abs(x), 1e-9))))) for x in dl]; O["T2"][f] = dict(delta=dl, chance=pw, word=w); say(f"  [{f}] truth = halo of 0.85 / 1.01 / 1.17 / 1.38e12: Delta " + " / ".join(f"{x:+.1f}" for x in dl) + "; chance of failing " + " / ".join(f"{100 * x:.0f} %" for x in pw) + f" -> **{w}**")
    # ---- T3
    say("\n== T3 Cepheids and Gaia-placed giants, measured and shared errors ==\n  ring   Cepheids: speed, error, excess canonical | alt      giants: the same"); O["rings"] = {k: np.asarray(v).tolist() for k, v in d.items()}
    for r in GC.RG:
        s = f"  {r:>3}  "
        for t in (True, False): i = np.where((d["ceph"] == t) & (d["ring"] == r))[0]; s += f"   {d['V'][i[0]]:6.1f} +- {d['e'][i[0]]:3.1f}  {E['canonical'][i[0]]:+5.1f} | {E['alt'][i[0]]:+5.1f}" if len(i) else "                .                "
        say(s)
    O["T3"] = U
    for n, u in U.items():
        for f in FT: x = u[f]; say(f"  [{f}] {n:<9} N {x['N']}: chi2 form B {x['F'][0]:.1f} (s {x['F'][1]:.3f}, p {x['pF']:.2g}), best halo {x['L'][x['best']][0]:.1f} ({LF.MASSES[x['best']] / 1e12:.2f}e12, s {x['L'][x['best']][1]:.3f}, p {x['pL']:.2g}), halo fitted to DR3 {x['NFW'][0]:.1f} (p {x['pN']:.2g}); **Delta {x['delta']:+.1f}** (over R0 {min(x['deltas']):+.1f} to {max(x['deltas']):+.1f}); {x['label']}; MWB1 {x['mwb1']} -> {'**' if n == 'both' else ''}{x['word']}{'**' if n == 'both' else ''}")
    O["extra"] = {}; say("  with an extra error shared by all rings beyond 12 kpc (km/s):")
    for s, q in XT.items(): O["extra"][s] = {f: [q[f]["delta"], q[f]["word"], q[f]["pF"], q[f]["pL"]] for f in FT}; say(f"    {s:4.1f}: " + "   ".join(f"[{f}] Delta {q[f]['delta']:+.1f}, {q[f]['word']}" for f in FT))
    # ---- words and fragility
    T1B = [n for n in T if n not in ("repaired", "official", "random errors only", "only the stray bin repaired", "M1 slope reversed")]; T1B = [j[0] for j in J1 if j[0] in T1B]
    say("\n== one change at a time =="); O["T1 brackets"], O["T3 brackets"] = {}, {}
    for n in T1B: O["T1 brackets"][n] = {f: [T[n]["res"][f]["delta"], T[n]["res"][f]["word"], T[n]["res"][f]["own_LFL1"]["vector"]] for f in FT}; say(f"  T1 {n:<26}" + "   ".join(f"[{f}] Delta {T[n]['res'][f]['delta']:+6.2f} {T[n]['res'][f]['word']}" for f in FT))
    for n, u in B3.items(): O["T3 brackets"][n] = {f: [u[f]["delta"], u[f]["word"], u[f]["label"], u[f]["mwb1"], u[f]["pF"], u[f]["pL"]] for f in FT}; say(f"  T3 {n:<38}" + "   ".join(f"[{f}] Delta {u[f]['delta']:+5.1f} {u[f]['word']}" for f in FT))
    O["words"] = {}
    for f in FT: a, b = rp["res"][f]["word"], U["both"][f]["word"]; w = lane(a, b); al = {lane(T[n]["res"][f]["word"], b) for n in T1B} | {lane(a, u[f]["word"]) for u in B3.values()}; fr = al != {w}; O["words"][f] = dict(T1=a, T2=O["T2"][f]["word"], T3=b, lane=w + (" (FRAGILE)" if fr else ""), others=sorted(al - {w}), changed_by=[n for n in T1B if lane(T[n]["res"][f]["word"], b) != w] + [n for n, u in B3.items() if lane(a, u[f]["word"]) != w])
    say("\n== mutations =="); v15 = lambda n: float(np.interp(15., T[n]["curve"]["R"], T[n]["curve"]["vc"])); [check(*x) for x in muts([v15(n) for n in ("M1 slope reversed", "only the stray bin repaired", "repaired")], {f: S.curve("RMv", f, R)[100] for f in FT}, H.curve("3", "canonical", R)[100], U["both"], NS, R)]; O["M4"] = {f: [NS[f]["F"][0], NS[f]["delta"], NS[f]["label"]] for f in FT}
    say("\n== words =="); [say(f"  [{f}] T1 {w['T1']}; T2 {w['T2']}; T3 {w['T3']}  ->  **{w['lane']}**" + (f"   (changed by: {', '.join(w['changed_by'])})" if w["changed_by"] else "")) for f, w in O["words"].items()]; O["failed checks"] = BAD; O["curves"] = {n: {k: T[n]["curve"][k] for k in ("R", "vc", "lo", "hi", "h_vR2", "slope_15_27p5", "slope_err")} for n in ("official", "repaired")}; O["published"] = PUB
    say(f"\nfailed checks: {BAD or 'none'}; {time.time() - t0:.0f} s"); json.dump(O, open(os.path.join(C.HERE, "mgr1.json"), "w"), indent=1, default=float); json.dump(rp["file"], open(os.path.join(C.HERE, "mgr1_sb1_repaired_mwb1.json"), "w"), indent=1); open(os.path.join(C.HERE, "mgr1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)

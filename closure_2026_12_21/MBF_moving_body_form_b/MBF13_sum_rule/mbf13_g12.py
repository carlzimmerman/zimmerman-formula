#!/usr/bin/env python3
"""MBF13 (a): the record's own G12 scorer re-run with form B's stellar curve scaled by the co-falling speed factor k.
The scorer is g12_rule.py, copied byte-identical from MGR1 (sha256 checked); MGR1's mgr1_core.py is imported read-only from its
folder; nothing is written outside this folder. Only the framework's in-plane model "RMv" of the sealed CFG553 object is scaled
(curve and the speed-row bands times k; slope bands shifted by the log-log slope of k); halos, fitted NFW and data untouched.
Run: python3 -B mbf13_g12.py      MBF13_MUTATE=1: the curve is scaled by 1/k (B^+1/2), the patch check must fail.
Information only; mu_K = 0; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; moves no gate word."""
import copy, hashlib, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MGR1 = os.path.join(ROOT, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")
SWP1 = os.path.join(ROOT, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4")
MUT = os.environ.get("MBF13_MUTATE", "0") == "1"
TAG = "_MUTATE" if MUT else ""
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
assert sha(os.path.join(HERE, "g12_rule.py")) == sha(os.path.join(MGR1, "g12_rule.py")), "the copy is not MGR1's g12_rule.py"
sys.dont_write_bytecode = True
sys.path.insert(0, HERE); sys.path.insert(1, MGR1)
import g12_rule as R                                   # this folder's byte-identical copy
assert os.path.dirname(os.path.abspath(R.__file__)) == HERE and os.path.dirname(os.path.abspath(R.C.__file__)) == MGR1
S, H, LF, MW, FT, C = R.S, R.H, R.LF, R.MW, R.FT, R.C
LOG, BAD, OUT = [], [], {"mutate": MUT}
t0 = time.time()


def say(s=""):
    print(s, flush=True); LOG.append(s)


def check(n, ok):
    say(f"  {'PASS' if ok else 'FAIL'}  {n}"); BAD.extend([] if ok else [n]); return ok


A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}     # SWP1's values (record)
KPC, KMS = 3.0856775814913673e19, 1e3
VAR = MW.VAR
D0 = copy.deepcopy(S.d)                                                      # the sealed object as loaded (sha-checked by MWB1)
R2, R5 = np.array(D0["grids"]["P2_R"], float), np.array(D0["grids"]["P5_R"], float)
R0S = float(D0["settings"]["R0_kpc"])
SPEED = {"P2_Vc_R0": R0S, "P2_V20": 20.0, "P5_V30": 30.0, "P5_V40": 40.0, "P5_V50": 50.0, "P5_V60": 60.0, "P5_V60_sph(added)": 60.0}
MEAN = {"P5_mean_30_60": "Vc", "P5_mean_30_60_sph(added)": "Vc_sph"}
SLOPE = {"P2_slope_15_22": (15.0, 22.0), "P2_slope_15_27.5": (15.0, 27.5)}
mu = lambda x: x / (1 + x)


def kfun(spec, f, v, R, which="Vc"):
    """speed factor at radii R (kpc) for variant v on footing f; spec = ('const', k) or ('mu_e', None)"""
    R = np.asarray(R, float)
    if spec[0] == "const":
        return np.full(R.shape, spec[1])
    p = D0["predictions"][f]["RMv"][v]
    Rg = np.concatenate([R2, R5]); Vg = np.concatenate([np.array(p["P2"]["Vc"], float), np.array(p["P5"]["Vc" if which == "Vc" else "Vc_sph"], float)])
    V = np.interp(R, Rg, Vg)
    x = (V * KMS) ** 2 / (R * KPC * A0[f])
    return np.sqrt(mu(x))


def loglog_slope(R, y):
    A = np.vstack([np.ones_like(R), np.log(R)]).T
    return float(np.linalg.lstsq(A, np.log(y), rcond=None)[0][1])


def patch(spec):
    """write the scaled RMv into S.d (both footings, each with its own spec); returns the expected arrays for the check"""
    S.d = copy.deepcopy(D0); exp = {}
    for f in FT:
        sp_ = spec[f]
        for v in VAR:
            p = S.d["predictions"][f]["RMv"][v]; p0 = D0["predictions"][f]["RMv"][v]
            k2, k5 = kfun(sp_, f, v, R2), kfun(sp_, f, v, R5); k5s = kfun(sp_, f, v, R5, "sph")
            use = (lambda k: 1 / k) if MUT else (lambda k: k)            # M: B^+1/2 in place of B^-1/2
            p["P2"]["Vc"] = (np.array(p0["P2"]["Vc"]) * use(k2)).tolist(); p["P5"]["Vc"] = (np.array(p0["P5"]["Vc"]) * use(k5)).tolist()
            p["P5"]["Vc_sph"] = (np.array(p0["P5"]["Vc_sph"]) * use(k5s)).tolist()
            exp[(f, v)] = (np.array(p0["P2"]["Vc"]) * k2, np.array(p0["P5"]["Vc"]) * k5)
        for q, b in S.d["bands"][f]["RMv"].items():
            at = np.array(D0["bands"][f]["RMv"][q]["at_s"], float); fac = None
            if q in SPEED:
                fac = np.array([kfun(sp_, f, v, [SPEED[q]], "sph" if "sph" in q else "Vc")[0] for v in VAR])
                new = at * ((1 / fac) if MUT else fac)
            elif q in MEAN:
                m = (R5 >= 30) & (R5 <= 60); fac = []
                for v in VAR:
                    V = np.array(D0["predictions"][f]["RMv"][v]["P5"][MEAN[q]], float)[m]; kk = kfun(sp_, f, v, R5[m], "sph" if "sph" in q else "Vc")
                    fac.append(float((kk * V).mean() / V.mean()))
                fac = np.array(fac); new = at * ((1 / fac) if MUT else fac)
            elif q in SLOPE:
                lo, hi = SLOPE[q]; m = (R2 >= lo) & (R2 <= hi)
                fac = np.array([loglog_slope(R2[m], kfun(sp_, f, v, R2[m])) for v in VAR]); new = at + ((-fac) if MUT else fac)
            else:
                continue                                                  # vertical rows: no G12 vote reads them
            b["at_s"] = new.tolist(); exp[(f, q)] = at * fac if q not in SLOPE else at + fac
    R.gate.seen.clear(); R.votes.seen.clear()
    return exp


def patch_ok(exp):
    ok = True
    for f in FT:
        cs = S.curve_at_s("RMv", f)
        for i, v in enumerate(VAR):
            e2, e5 = exp[(f, v)]; ok &= np.allclose(cs[i], np.concatenate([e2, e5]), rtol=1e-12, atol=1e-12)
        for q in list(SPEED) + list(MEAN) + list(SLOPE):
            ok &= np.allclose(S.band("RMv", f, q)[2], exp[(f, q)], rtol=1e-12, atol=1e-12)
    return bool(ok)


def against_set(rows):
    cast = {r: [x[1] for x in v if x[1]] for r, v in rows.items()}
    return {r for r, v in cast.items() if v and all(x == "against" for x in v)}


def vote_map(rows):
    return {(r, x[0]): x[1] for r, v in rows.items() for x in v}


# ---------------------------------------------------------------- measurement lists
PUB = R.published()
BRO = [json.load(open(os.path.join(SWP1, f"swp1_brooks_cut{k}.json"))) for k in (1, 2, 3)]
L1, L2 = PUB, PUB + BRO
MON = PUB[1]                                                              # Monari's curve (for the information gap)


def monari_gaps(f):
    """the record's information line: Monari's curve with independent points (its file carries the 3 km/s), gap at the paper's R0 and each R0 of the set"""
    b = copy.deepcopy(MON); s_ = np.array(b["curve"]["sigma_stat"], float); b["g12"].update(correlation="covariance", cov=np.diag(s_ ** 2).tolist())
    V = np.array(b["curve"]["V"], float); Rr = np.array(b["curve"]["R"], float)
    out = {}
    for r0 in (b["R0_kpc"], *MW.R0_SET):
        q = C.compare(f, Rr * 8.122 / r0, V, R.cov_of(b, V)); out[f"{r0:g}"] = (float(q["delta"]), q["label"])
    return out


def distances(A, f):
    """measured value's distance from the scaled form B band, in sigma (scalar files and the curve-derived rows at the paper's R0 and each R0)"""
    out = []
    for a in A:
        if "scalars" in a:
            for q, v in a["scalars"].items():
                sg = math.hypot(v["sigma_stat"], v.get("sigma_sys", 0.0)); lo, hi = S.band("RMv", f, q)[:2]
                out.append((a["id"], q, "-", v["value"], sg, lo, hi, MW.dist(v["value"], sg, lo, hi), "below band" if v["value"] < lo else "above band" if v["value"] > hi else "inside"))
        if "curve" in a:
            for r0 in (a["R0_kpc"], *MW.R0_SET):
                sc = MW.score_curve(S, a, f, r0)
                for q in ("P2_Vc_R0", "P2_V20"):
                    if q in sc:
                        lo, hi = S.band("RMv", f, q)[:2]; m, sg = sc[q]["value"], sc[q]["sigma"]
                        out.append((a["id"], q, f"{r0:g}", m, sg, lo, hi, MW.dist(m, sg, lo, hi), "below band" if m < lo else "above band" if m > hi else "inside"))
    return out


# ---------------------------------------------------------------- the B values
SUN = {"graded": 1.778e-10, "measured": 2.32e-10}
QEFE = {"canonical": {"graded": 1.27, "measured": 1.22}, "alt": {"graded": 1.32, "measured": 1.26}}   # MBF4 RESULT line 214
GV = {"canonical": 1.0425, "alt": 1.0601}
SPECS = [("B = 1 (control)", {f: ("const", 1.0) for f in FT}, {f: 1.0 for f in FT}),
         ("B_min literal: B = gamma_v, k = B^-1/2", {f: ("const", GV[f] ** -0.5) for f in FT}, {f: GV[f] for f in FT}),
         ("B_min corrected (erratum, POST HOC): B = gamma_v^2, k = 1/gamma_v", {f: ("const", 1 / GV[f]) for f in FT}, {f: GV[f] ** 2 for f in FT}),
         ("1 + Q_EFE/M_b, graded field at the Sun (carried to every radius)", {f: ("const", QEFE[f]["graded"] ** -0.5) for f in FT}, {f: QEFE[f]["graded"] for f in FT}),
         ("1 + Q_EFE/M_b, measured field at the Sun (carried to every radius)", {f: ("const", QEFE[f]["measured"] ** -0.5) for f in FT}, {f: QEFE[f]["measured"] for f in FT}),
         ("1/mu_e per radius (the sealed curve's own field)", {f: ("mu_e", None) for f in FT}, {f: None for f in FT}),
         ("1/mu_e, graded field at the Sun (constant)", {f: ("const", mu(SUN["graded"] / A0[f]) ** 0.5) for f in FT}, {f: 1 / mu(SUN["graded"] / A0[f]) for f in FT}),
         ("1/mu_e, measured field at the Sun (constant)", {f: ("const", mu(SUN["measured"] / A0[f]) ** 0.5) for f in FT}, {f: 1 / mu(SUN["measured"] / A0[f]) for f in FT})]

say("MBF13 (a): G12 scorer re-run with form B's stellar curve scaled. Information only; kappa = 1/2, 5.41, L* FITTED; footings never pooled." + ("  [MUTATE]" if MUT else ""))
say(f"  scorer copy sha256 {sha(os.path.join(HERE, 'g12_rule.py'))[:16]} = MGR1's; mgr1_core from MGR1 (read-only); lists L1 = {[a['id'] for a in L1]}; L2 = L1 + {[a['id'] for a in BRO]}")

# order check: the band's at_s follows MWB1's VAR order (each band value equals that s-curve's own sealed scalar; first run used grid
# interpolation at R0 with a 0.05 km/s line, which the 1-kpc grid misses by 0.08 km/s: DEPARTURES D1)
ordok = all(abs(D0["bands"][f]["RMv"][q]["at_s"][i] - val(f, v)) < 1e-9 for f in FT for i, v in enumerate(VAR)
            for q, val in (("P2_Vc_R0", lambda f, v: D0["predictions"][f]["RMv"][v]["P2"]["Vc_R0"]), ("P2_V20", lambda f, v: D0["predictions"][f]["RMv"][v]["P2"]["V20"]),
                           ("P5_V50", lambda f, v: D0["predictions"][f]["RMv"][v]["P5"]["Vc"][2]), ("P2_slope_15_22", lambda f, v: D0["predictions"][f]["RMv"][v]["P2"]["slope_15_22"])))
check("K0 the bands' at_s run in MWB1's VAR order (P2_Vc_R0, P2_V20, P5_V50 and the 15-22 slope bands equal each s-curve's own sealed value)", ordok)
H0 = {r: H.band(r) for r in (8.122, 20.0, 50.0)}; N0 = {f: S.band("NFW", f, "P2_V20")[:2] for f in FT}

RES = {}
for label, spec, Bv in SPECS:
    exp = patch(spec)
    ok = patch_ok(exp)
    check(f"K2 [{label}] the patched curve and bands equal the sealed ones times k (slopes shifted by dln k/dln R)", ok)
    check(f"K3 [{label}] halos and fitted NFW untouched", all(H.band(r) == H0[r] for r in H0) and all(S.band("NFW", f, "P2_V20")[:2] == N0[f] for f in FT))
    e = RES[label] = {}
    for f in FT:
        w1, rows1 = R.word(L1, f); w2, rows2 = R.word(L2, f)
        Rg = np.array([R0S, 15, 20, 22, 27.5, 30, 40, 50, 60], float)
        drops = []
        for r in Rg:
            dv = [float(np.interp(r, np.concatenate([R2, R5]), np.concatenate([np.array(D0["predictions"][f]["RMv"][v]["P2"]["Vc"]), np.array(D0["predictions"][f]["RMv"][v]["P5"]["Vc"])])) * (1 - kfun(spec[f], f, v, [r])[0])) for v in VAR]
            drops.append((float(r), min(dv), max(dv)))
        e[f] = dict(B=Bv[f], word_L1=w1, word_L2=w2, rows_L2=rows2, rows_L1=rows1, against_L2=sorted(against_set(rows2)), against_L1=sorted(against_set(rows1)),
                    drops=drops, monari_gap=monari_gaps(f), distances=distances(L2, f))
R.gate.seen.clear(); R.votes.seen.clear(); S.d = copy.deepcopy(D0)

# ---------------------------------------------------------------- control against the record
say("\n== control: B = 1 reproduces the record")
MG = json.load(open(os.path.join(MGR1, "g12_rule.json"))); SW = json.load(open(os.path.join(SWP1, "swp1_g12_rule.json"))); SJ = json.load(open(os.path.join(SWP1, "swp1.json")))
c = RES["B = 1 (control)"]
for f in FT:
    rec = {(r, x[0]): x[1] for r, v in MG[f]["rows"].items() for x in v}
    mine = {k: v for k, v in vote_map(c[f]["rows_L1"]).items()}
    check(f"K1 [{f}] L1 votes equal g12_rule.json, word {c[f]['word_L1']} = {MG[f]['word']}", rec == mine and c[f]["word_L1"] == MG[f]["word"])
    b1 = {(r, x[0]): x[1] for r, v in SW[f]["rows"].items() for x in v}
    mine2 = {k: v for k, v in vote_map(c[f]["rows_L2"]).items() if k[1] in [a["id"] for a in L1] + ["Brooks, cut 1"]}
    cuts = {x["id"]: x["vote"] for x in SJ["T2"][f]["cuts"]}
    mine3 = {k[1]: v for k, v in vote_map(c[f]["rows_L2"]).items() if k[0] == "P5_V50"}
    check(f"K1 [{f}] L2 votes equal swp1_g12_rule.json (cut 1) and swp1.json T2 (cuts 1-3); word {c[f]['word_L2']}", b1 == mine2 and cuts == mine3 and c[f]["word_L2"] == {"canonical": "NOT DECIDED", "alt": "FAILS"}[f])
CONTROL_OK = not BAD

# ---------------------------------------------------------------- tables
for label, spec, Bv in SPECS:
    say(f"\n== {label}")
    for f in FT:
        e = RES[label][f]; Bs = "per radius" if e["B"] is None else f"{e['B']:.4f}"
        say(f"  [{f}] B {Bs}; word L2 **{e['word_L2']}** (L1 {e['word_L1']}); rows against (L2): {e['against_L2'] or 'none'}")
        say("      drop V_RMv (1 - k), km/s (min..max over the five s-curves): " + "; ".join(f"{r:g} kpc {a:.2f}..{b:.2f}" for r, a, b in e["drops"]))
        for r, v in e["rows_L2"].items():
            for i, x, y in v:
                say(f"      {r:<18} {i:<16} {x or 'no vote':<12} {y}")
        say("      distances from the scaled form B band (sigma; line 3): " + "; ".join(f"{i} {q}{'' if r0 == '-' else ' R0 ' + r0} {m:.1f}+-{s:.1f} vs [{lo:.1f}, {hi:.1f}] {d:.2f} {w}" for i, q, r0, m, s, lo, hi, d, w in e["distances"]))
        say("      Monari's whole curve, independent points (information line; no vote, correlations unpublished): " + "; ".join(f"R0 {r0} gap {g_:+.1f} {l}" for r0, (g_, l) in e["monari_gap"].items()))

# ---------------------------------------------------------------- door words
say("\n== door words (frozen in CANDIDATES.md): DOOR-SHUT-BY-SUM-RULE iff at B_min a row goes against form B on L2 that does not at B = 1 (or a voting whole curve at gap <= -9)")
DOOR = {}
base = RES["B = 1 (control)"]
for label in ("B_min literal: B = gamma_v, k = B^-1/2", "B_min corrected (erratum, POST HOC): B = gamma_v^2, k = 1/gamma_v"):
    for f in FT:
        e = RES[label][f]; new = sorted(set(e["against_L2"]) - set(base[f]["against_L2"])); gone = sorted(set(base[f]["against_L2"]) - set(e["against_L2"]))
        vm0, vm1 = vote_map(base[f]["rows_L2"]), vote_map(e["rows_L2"])
        newv = sorted(k for k in vm1 if vm1[k] == "against" and vm0.get(k) != "against"); lostv = sorted(k for k in vm0 if vm0[k] == "against" and vm1.get(k) != "against")
        w = "NOT EVALUABLE" if not CONTROL_OK else "DOOR-SHUT-BY-SUM-RULE" if new else "DOOR-OPEN"
        gaps = sorted(((d - 3.0, i, q, r0) for i, q, r0, m, s, lo, hi, d, ww in e["distances"] if ww == "below band" or ww == "above band"), key=lambda t: -t[0])
        DOOR[f"{label} | {f}"] = dict(word=w, rows_newly_against=new, rows_no_longer_against=gone, new_votes_against=[list(k) for k in newv], votes_no_longer_against=[list(k) for k in lostv],
                                       word_L2=e["word_L2"], monari_gap=e["monari_gap"])
        say(f"  [{f}] {label}: **{w}**; rows newly against: {new or 'none'}; rows no longer against: {gone or 'none'}; new votes against: {newv or 'none'}; "
            f"votes no longer against: {lostv or 'none'}; scorer word {e['word_L2']}")
        r0w = {r0: l for r0, (g_, l) in e["monari_gap"].items()}
        say(f"      Monari information gap by R0: " + ", ".join(f"{r0} {g_:+.1f}" for r0, (g_, l) in e["monari_gap"].items()) + ("" if len(set(r0w.values())) == 1 else "  (label differs across the R0 set)"))

# monotonicity in B (the addendum's claim), on L2
say("\n== is a larger B always worse? rows against on L2, by B")
for label, spec, Bv in SPECS:
    say(f"  {label:<70} " + "  ".join(f"[{f}] {RES[label][f]['word_L2']}: {RES[label][f]['against_L2'] or 'none'}" for f in FT))

OUT.update(results={k: {f: {kk: vv for kk, vv in v[f].items() if kk not in ('rows_L1',)} for f in FT} for k, v in RES.items()}, doors=DOOR, failed=BAD, control_ok=CONTROL_OK)
say(f"\nfailed checks: {BAD or 'none'}; {time.time() - t0:.0f} s")
json.dump(OUT, open(os.path.join(HERE, f"mbf13_g12{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
open(os.path.join(HERE, f"mbf13_g12{TAG}.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(1 if BAD else 0)

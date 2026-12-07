# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA9 (FROZEN_CRITERIA.md, 0df40ad278): kill test of the simplest kinetic-polarization candidate.
Part 1 form-free matched pairs in (log g_N/a0, log R_c); Part 2 forms S1 / S2 with s = V_c^2 / (2 v*^2), v* = 669 km/s
(the pasted text's number), V_c from the form's own prediction by fixed point.
    python3 -I -B pa9.py      -> pa9.out, pa9.json (this folder only)
Read-only executions: PA7's pa7.py (PA5 grader), SVO1's svo1.py up to its statistics section (CDT1 / UDP1 / QX18),
QX5's qx5.py up to its sample-building line (X-COP).  Nothing outside this folder is written.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FOOTS = ("canonical", "alt"); VSTAR = 669.0e3; SEED = 20261208; LINE_CLASS = 0.15; FOOTER = (
    "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

def run_prefix(path, marker, name):
    src = open(path).read(); cut = src.index(marker)
    ns = {"__file__": path, "__name__": name}; saved = sys.argv; sys.argv = [path]
    try: exec(compile(src[:cut], path, "exec"), ns)
    finally: sys.argv = saved
    return ns

# ---------------------------------------------------------------- read-only loads
_cwd = os.getcwd(); _argv = sys.argv; sys.argv = ["pa7.py", "A"]
sys.path.insert(0, os.path.join(REPO, "particle_path_a", "PA7_forward_halo_compiler_sparc"))
import pa7 as P7                                    # read-only import (PA5 grader inside)
sys.argv = _argv; os.chdir(_cwd)
P5, Q8 = P7.P5, P7.Q8
SV = run_prefix(os.path.join(REPO, "closure_2026_12_07", "SVO1_second_variable_ordering", "svo1.py"),
                "# ---------------------------------------------------------------- statistics", "svo1_exec")
CD = SV["C"]; QE = SV["Q"]
QX5 = run_prefix(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"), "XC, SP, EL, LE, GR = ", "qx5_exec")
XC = QX5["xcop"](); XG, XMS, XKPC = QX5["G"], QX5["MS"], QX5["KPC"]
QX20_KA = {"canonical": 0.467499, "alt": 0.434523}; PA7_KA1 = {"canonical": 0.056047, "alt": 0.055826}

def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))
def model(form, gN, a0, s, T=0.0):
    """form 'L' (law), 'S1', 'S2'; T = log10 multiplier (rule-6 term, D only)."""
    gN = np.maximum(gN, 1e-300)
    if form == "S1": return gN * nu(gN / (a0 * (1 + s))) * 10 ** T
    gl = gN * nu(gN / a0) * 10 ** T
    if form == "S2": return gN + (gl - gN) * (1 + s)
    return gl

# ---------------------------------------------------------------- systems (U, E, C): points R (m), gN, gobs
def systems(f):
    a0u = CD["A0"][f]; Drows, Urows = SV["build_DU"](f); Erows, _ = SV["build_E"](f)
    sU = {p["name"]: p for p in Urows}; U = []
    for r in CD["ROWS"]:
        if r["name"] not in sU: continue
        pts, _ = CD["rowgeom"](r, f); x = CD["RES"][f][r["name"]]
        U.append(dict(name=r["name"], R=np.array([p[0] for p in pts]), gN=np.array([p[1] for p in pts]),
                      go=np.array([p[3] for p in pts]), shift=x["shift"], s=sU[r["name"]]["s"], a0=a0u,
                      X2=sU[r["name"]]["X2"], X3=sU[r["name"]]["X3"], r_svo=sU[r["name"]]["r"]))
    assert len(U) == 106
    a0e = QE["A0"][f]; sE = {p["name"]: p for p in Erows}; E = []
    for g in QE["GAL"]:
        rk = np.array([m * g["Re"] for m in QE["RADII"]]); rm = rk * QE["KPC"]
        gN = np.array([QE["G"] * g["Mstar"](x, g["uk"]) * QE["MS"] for x in rk]) / rm ** 2
        go = np.array([QE["G"] * g["Mobs"](x) * QE["MS"] for x in rk]) / rm ** 2
        e = sE[g["name"]]
        E.append(dict(name=g["name"], R=rm, gN=gN, go=go, shift=0.0, s=e["s"], a0=a0e, X2=e["X2"], X3=e["X3"], r_svo=e["r"]))
    a0c = QX5["A0"][f]; byn = {}
    for z in XC: byn.setdefault(z["name"], []).append(z)
    C = []
    for nm, zz in sorted(byn.items()):
        rm = np.array([z["r_kpc"] for z in zz]) * XKPC
        gN = np.array([XG * z["M_b"] * XMS for z in zz]) / rm ** 2; go = np.array([XG * z["M_obs"] * XMS for z in zz]) / rm ** 2
        C.append(dict(name=nm, R=rm, gN=gN, go=go, shift=0.0, a0=a0c, X2=float(np.mean(np.log10(gN / a0c))),
                      X3=math.log10(float(np.mean(rm)) / XKPC)))
    D = [dict(name=p["name"], r=p["r"], s=p["s"], X2=p["X2"], X3=p["X3"]) for p in Drows]
    return D, U, E, C

def sys_eval(p, form, vstar):
    """returns residual (dex), s, converged; fixed point on the form's own V_c^2 = mean g_model R."""
    s = 0.0; ok = True
    if form != "L":
        for _ in range(500):
            sn = float(np.mean(model(form, p["gN"], p["a0"], s) * p["R"])) / (2 * vstar ** 2)
            if not math.isfinite(sn): ok = False; break
            if abs(sn - s) < 1e-10: s = sn; break
            s = sn
        else: ok = False
    g = model(form, p["gN"], p["a0"], s)
    return float(np.mean(np.log10(p["go"] / g))) + p["shift"], s, ok

def wmean(r, s):
    w = 1 / np.asarray(s) ** 2; return float(np.sum(w * np.asarray(r)) / np.sum(w))

def class_eval(S, form, vstar):
    out = [sys_eval(p, form, vstar) for p in S]
    r = [o[0] for o in out]; ss = [o[1] for o in out]; nf = [p["name"] for p, o in zip(S, out) if not o[2]]
    return dict(mean=wmean(r, [p["s"] for p in S]), r=r, s_vals=ss, nofix=nf)

# ---------------------------------------------------------------- D: T2.SPARC through PA5's grader
SPSET = {f: {it["name"]: it for it in P5.sparc_set(f)} for f in FOOTS}
def gradeD(f, form, vstar):
    a0 = Q8.FOOT[f]; rows = []; s50 = []; nofix = []
    for q in P5.Q.GALS:
        GB = q["GB"]; T = SPSET[f][q["name"]]["Tf"]; Rm = np.asarray(q["R"], float)[-3:, None] * Q8.KPC_S
        s = np.zeros(GB.shape[1])
        if form != "L":
            for it in range(500):
                sn = np.mean(model(form, GB, a0, s, T)[-3:] * Rm, axis=0) / (2 * vstar ** 2)
                if np.max(np.abs(sn - s)) < 1e-10: s = sn; break
                s = sn
            else: nofix.append(q["name"])
            if not np.all(np.isfinite(s)): nofix.append(q["name"])
        rows.append(P5.fit_mean(q, np.log10(np.maximum(model(form, GB, a0, s, T), 1e-300))))
        s50.append(float(s[P7.I50]))
    g = P5.pool(rows); g["s_at_U050"] = [float(np.min(s50)), float(np.median(s50)), float(np.max(s50))]; g["nofix"] = nofix
    return g

# ---------------------------------------------------------------- Part 1
def ms(pp, key):
    y = np.array([p[key] for p in pp]); w = 1 / np.array([p["s"] for p in pp]) ** 2
    m = float(np.sum(w * y) / np.sum(w)); e = math.sqrt(1 / np.sum(w))
    if len(pp) > 1: e = max(e, float(np.std(y, ddof=1)) / math.sqrt(len(pp)))
    return m, e
def matched(cls, key="r"):
    out = {}; ks = list(cls)
    for i in range(len(ks)):
        for j in range(i + 1, len(ks)):
            A, B = cls[ks[i]], cls[ks[j]]
            xb = np.array([[p["X2"], p["X3"]] for p in B]); xa = np.array([[p["X2"], p["X3"]] for p in A])
            mA = [p for p in A if np.any(np.all(np.abs(xb - [p["X2"], p["X3"]]) <= 0.2, axis=1))]
            mB = [p for p in B if np.any(np.all(np.abs(xa - [p["X2"], p["X3"]]) <= 0.2, axis=1))]
            k = f"{ks[i]}-{ks[j]}"
            if len(mA) < 5 or len(mB) < 5: out[k] = dict(word="NO OVERLAP", nA=len(mA), nB=len(mB)); continue
            (ma, ea), (mb, eb) = ms(mA, key), ms(mB, key); d = ma - mb; sg = math.hypot(ea, eb)
            out[k] = dict(nA=len(mA), nB=len(mB), mean_A=ma, mean_B=mb, diff=d, sigma=sg,
                          different=bool(abs(d) > 0.10 and abs(d) >= 2 * sg), _mA=mA, _mB=mB)
    return out
def p1word(M):
    ev = [m for m in M.values() if "diff" in m]
    if not ev: return "NO OVERLAP"
    return "SAME BARYONS, DIFFERENT MISS" if any(m["different"] for m in ev) else "NOT SHOWN"
def strip(M): return {k: {a: b for a, b in v.items() if not a.startswith("_")} for k, v in M.items()}

# ---------------------------------------------------------------- run
RES = dict(criteria="FROZEN_CRITERIA.md (0df40ad278)", departures="DEPARTURES.md D1 (025cfd4e5a)", vstar_kms=669.0, vstar_source="the pasted text's number; not found in the record", foot={})
P("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.")
P("PA9: kinetic-polarization candidate, simplest forms S1 / S2, v* = 669 km/s (pasted text's number). Footings never pooled.")
for f in FOOTS:
    D, U, E, C = systems(f); FR = {}
    P(f"\n================ [{f}] a0 grader {Q8.FOOT[f]:.4e} / classes {CD['A0'][f]:.6e} ================")
    P(f"  n: D(Part 1) {len(D)}, U {len(U)}, E {len(E)}, C {len(C)} (X-COP systems: {', '.join(p['name'] for p in C)})")
    # C errors: class SD of the s = 0 residual, floor 0.05
    rC0 = [sys_eval(p, "L", VSTAR)[0] for p in C]; sdC = max(float(np.std(rC0, ddof=1)), 0.05) if len(C) > 1 else 0.05
    for p, r0 in zip(C, rC0): p["s"] = sdC; p["r"] = r0
    for p in U: p["r"] = sys_eval(p, "L", VSTAR)[0]
    for p in E: p["r"] = sys_eval(p, "L", VSTAR)[0]
    # ---------------- Part 2 controls at s = 0
    dL = gradeD(f, "L", VSTAR)
    ctl = dict(D=dict(got=dL["rms"], target=PA7_KA1[f], ok=bool(abs(dL["rms"] - PA7_KA1[f]) < 1e-6)),
               U=dict(got=wmean([p["r"] for p in U], [p["s"] for p in U]), target=wmean([p["r_svo"] for p in U], [p["s"] for p in U])),
               E=dict(got=wmean([p["r"] for p in E], [p["s"] for p in E]), target=wmean([p["r_svo"] for p in E], [p["s"] for p in E])))
    cpts = [math.log10(z["M_obs"] / (QX5["glaw"](XG * z["M_b"] * XMS / (z["r_kpc"] * XKPC) ** 2, QX5["A0"][f]) * (z["r_kpc"] * XKPC) ** 2 / XG / XMS)) for z in XC]
    ctl["C"] = dict(got=float(np.mean(cpts)) if cpts else float("nan"), target=QX20_KA[f])
    for k in ("U", "E", "C"): ctl[k]["ok"] = bool(abs(ctl[k]["got"] - ctl[k]["target"]) <= 0.02)
    if not C: ctl["C"]["ok"] = False
    for k, v in ctl.items(): P(f"  CONTROL s=0 {k}: {v['got']:+.6f} vs {v['target']:+.6f} -> {'OK' if v['ok'] else 'NOT EVALUABLE'}")
    FR["control_s0"] = ctl
    # ---------------- Part 2 forms
    CL = dict(U=U, E=E, C=C); P2 = {}
    P(f"  {'form':4s} | D rms / U_med (gate) | U mean | E mean | C mean | s ranges (D at U=0.50 / U / E / C: min, median, max)")
    law_line = dict(D=dL, U=class_eval(U, "L", VSTAR), E=class_eval(E, "L", VSTAR), C=class_eval(C, "L", VSTAR))
    for form in ("L", "S1", "S2"):
        d = law_line["D"] if form == "L" else gradeD(f, form, VSTAR)
        ce = {k: (law_line[k] if form == "L" else class_eval(v, form, VSTAR)) for k, v in CL.items()}
        ce3 = {k: class_eval(CL[k], form, 3 * VSTAR) for k in ("E", "C")} if form != "L" else None
        gates = {"D": dict(value=d["rms"], U=d["U"], passes=bool(d["gate"]), evaluable=ctl["D"]["ok"], nofix=d["nofix"])}
        for k in ("U", "E", "C"):
            gates[k] = dict(value=ce[k]["mean"], passes=bool(abs(ce[k]["mean"]) <= LINE_CLASS and not ce[k]["nofix"]),
                            evaluable=ctl[k]["ok"], nofix=ce[k]["nofix"],
                            s_range=[float(np.min(ce[k]["s_vals"])), float(np.median(ce[k]["s_vals"])), float(np.max(ce[k]["s_vals"]))] if ce[k]["s_vals"] else None)
        vctl = None
        if ce3 is not None:
            vctl = {k: dict(at_v=ce[k]["mean"], at_3v=ce3[k]["mean"], change=ce3[k]["mean"] - ce[k]["mean"]) for k in ce3}
            vok = all(abs(x["change"]) >= 1e-3 for x in vctl.values())
        else: vok = True
        if not gates["D"]["evaluable"] or not vok: word = "NOT EVALUABLE" + ("" if vok else " (control: v* x 3 does not move the hot classes)")
        else:
            fails = [k for k in ("D", "U", "E", "C") if gates[k]["evaluable"] and not gates[k]["passes"]]
            ne = [k for k in ("U", "E", "C") if not gates[k]["evaluable"]]
            word = ("KILLED (" + ", ".join(fails) + ")") if fails else ("SURVIVES THE GRADED CLASSES" + (f" ({', '.join(ne)} NOT EVALUABLE)" if ne else ""))
        P2[form] = dict(gates=gates, v3_control=vctl, word=word)
        sr = lambda k: ("%.3g, %.3g, %.3g" % tuple(gates[k]["s_range"])) if gates[k].get("s_range") else "-"
        P(f"  {form:4s} | {d['rms']:.6f} / {d['U']:.2f} ({'P' if d['gate'] else 'F'}) | {ce['U']['mean']:+.4f} | {ce['E']['mean']:+.4f} | "
          f"{ce['C']['mean']:+.4f} | D {d['s_at_U050'][0]:.3g}, {d['s_at_U050'][1]:.3g}, {d['s_at_U050'][2]:.3g} / U {sr('U')} / E {sr('E')} / C {sr('C')}"
          + (f" | no fixed point: {sum(len(g['nofix']) for g in gates.values())}" if form != "L" else ""))
        if vctl: P(f"       CONTROL v* x 3: " + ", ".join(f"{k} {x['at_v']:+.4f} -> {x['at_3v']:+.4f} ({x['change']:+.4f})" for k, x in vctl.items()) + f" -> {'behaves' if vok else 'MISBEHAVES'}")
        if form != "L": P(f"       WORD [{f}] {form}: {word}")
    FR["part2"] = P2
    # per-system hot table
    P("  per-system hot residuals (law / S1 / S2):")
    for k in ("E", "C"):
        for p in CL[k]:
            a = [sys_eval(p, fm, VSTAR) for fm in ("L", "S1", "S2")]
            P(f"    {k} {p['name']:12s} {a[0][0]:+.3f} / {a[1][0]:+.3f} (s {a[1][1]:.3f}) / {a[2][0]:+.3f} (s {a[2][1]:.3f})")
    # ---------------- Part 1
    cls = dict(D=D, U=U, E=E, C=C)
    M = matched(cls); w1 = p1word(M)
    for k, m in M.items():
        if "diff" in m: P(f"  P1 matched (X2, X3 +-0.2) {k}: n {m['nA']}/{m['nB']}, {m['mean_A']:+.3f} vs {m['mean_B']:+.3f}, diff {m['diff']:+.3f} +- {m['sigma']:.3f}{'  DIFFERENT' if m['different'] else ''}")
        else: P(f"  P1 matched {k}: NO OVERLAP (n {m['nA']}/{m['nB']})")
    rng = np.random.default_rng(SEED); shuf = {}
    for k, m in M.items():
        if "diff" not in m: continue
        pool_ = m["_mA"] + m["_mB"]; nA = len(m["_mA"]); hits = []
        for _ in range(200):
            idx = rng.permutation(len(pool_)); A = [pool_[i] for i in idx[:nA]]; B = [pool_[i] for i in idx[nA:]]
            (ma, ea), (mb, eb) = ms(A, "r"), ms(B, "r"); d = ma - mb
            hits.append(abs(d) > 0.10 and abs(d) >= 2 * math.hypot(ea, eb))
        shuf[k] = dict(frac_different=float(np.mean(hits)), ok=bool(np.mean(hits) <= 0.05))
    rng = np.random.default_rng(SEED)
    plant = {c: [dict(p, H=0.36 * p["X2"] + rng.normal(0, p["s"])) for p in v] for c, v in cls.items()}
    MH = matched(plant, "H"); wH = p1word(MH)
    offs = {}
    for k, m in MH.items():
        if "diff" not in m: continue
        a = k.split("-")[0]
        po = {c: [dict(p, HO=p["H"] + (0.30 if c == a else 0.0)) for p in v] for c, v in plant.items()}
        mo = matched(po, "HO")[k]; offs[k] = dict(diff=mo.get("diff"), ok=bool(mo.get("different", False)))
    okc = all(x["ok"] for x in shuf.values()) and wH == "NOT SHOWN" and all(x["ok"] for x in offs.values())
    P(f"  P1 CONTROL shuffle: " + ", ".join(f"{k} {x['frac_different']:.3f}" for k, x in shuf.items()) + f" -> {'behaves' if all(x['ok'] for x in shuf.values()) else 'MISBEHAVES'}")
    P(f"  P1 CONTROL planted H: {wH} ({', '.join(f'{k} {m['diff']:+.3f}' for k, m in MH.items() if 'diff' in m)}) -> {'behaves' if wH == 'NOT SHOWN' else 'MISBEHAVES'}")
    P(f"  P1 CONTROL planted offset +0.30: " + ", ".join(f"{k} {x['diff']:+.3f}" for k, x in offs.items()) + f" -> {'behaves' if all(x['ok'] for x in offs.values()) else 'MISBEHAVES'}")
    w1f = w1 if okc else "NOT EVALUABLE (control)"
    P(f"  PART 1 WORD [{f}] (as frozen): {w1f}")
    # DEPARTURES D1 (025cfd4e5a): planted controls as rates over 200 seeded draws, printed beside the frozen word
    evk = [k for k, m in M.items() if "diff" in m]; hD = {k: 0 for k in evk}; oD = {k: 0 for k in evk}; hM = {k: [] for k in evk}
    for kk in range(200):
        rg = np.random.default_rng(SEED + kk)
        pl = {c: [dict(p, H=0.36 * p["X2"] + rg.normal(0, p["s"])) for p in v] for c, v in cls.items()}
        mh = matched(pl, "H")
        for k in evk:
            hD[k] += bool(mh[k].get("different", False)); hM[k].append(mh[k]["diff"]); a = k.split("-")[0]
            po = {c: [dict(p, HO=p["H"] + (0.30 if c == a else 0.0)) for p in v] for c, v in pl.items()}
            oD[k] += bool(matched(po, "HO")[k].get("different", False))
    d1 = dict(planted_H_mean_diff={k: float(np.mean(hM[k])) for k in evk}, planted_H_sd_diff={k: float(np.std(hM[k])) for k in evk}, planted_H_frac={k: hD[k] / 200 for k in evk}, planted_offset_frac={k: oD[k] / 200 for k in evk})
    okd1 = all(x["ok"] for x in shuf.values()) and all(v <= 0.05 for v in d1["planted_H_frac"].values()) and all(v >= 0.5 for v in d1["planted_offset_frac"].values())
    d1["word"] = w1 if okd1 else "NOT EVALUABLE (control)"
    P(f"  D1 planted H, fraction DIFFERENT over 200 draws: " + ", ".join(f"{k} {v:.3f}" for k, v in d1["planted_H_frac"].items())
      + " (mean diff " + ", ".join(f"{k} {d1['planted_H_mean_diff'][k]:+.3f} sd {d1['planted_H_sd_diff'][k]:.3f}" for k in evk) + ")" + "; planted offset: " + ", ".join(f"{k} {v:.3f}" for k, v in d1["planted_offset_frac"].items()) + f" -> {'behave' if okd1 else 'MISBEHAVE'}")
    P(f"  Part 1 word under D1 [{f}] (post result, beside): {d1['word']}")
    FR["part1"] = dict(matched=strip(M), word=w1f, raw_word=w1, word_d1=d1["word"], d1=d1,
                       controls=dict(shuffle=shuf, planted_H=dict(word=wH, matched=strip(MH)), planted_offset=offs))
    # ---------------- POST HOC
    hot = E + C; rng = np.random.default_rng(SEED); idx = rng.permutation(len(hot)); nf = len(hot) // 2
    fit, sc = [hot[i] for i in idx[:nf]], [hot[i] for i in idx[nf:]]; grid = np.geomspace(100e3, 20000e3, 400); ph = {}
    for form in ("S1", "S2"):
        cost = [wmean([sys_eval(p, form, v)[0] for p in fit], [p["s"] for p in fit]) ** 2 for v in grid]
        vb = float(grid[int(np.argmin(cost))])
        ph[form] = dict(vstar_fit_kms=vb / 1e3, fit_half_mean=wmean([sys_eval(p, form, vb)[0] for p in fit], [p["s"] for p in fit]),
                        score_half_mean=wmean([sys_eval(p, form, vb)[0] for p in sc], [p["s"] for p in sc]),
                        score_half_law=wmean([p["r"] for p in sc], [p["s"] for p in sc]),
                        fit_names=[p["name"] for p in fit])
        P(f"  POST HOC {form}: v* fitted on {nf} hot systems = {vb/1e3:.0f} km/s (fit-half mean {ph[form]['fit_half_mean']:+.3f}); "
          f"other {len(sc)}: {ph[form]['score_half_mean']:+.3f} (law {ph[form]['score_half_law']:+.3f}); U at that v*: {class_eval(U, form, vb)['mean']:+.3f}")
        ph[form]["U_at_fit"] = class_eval(U, form, vb)["mean"]; ph[form]["D_at_fit"] = gradeD(f, form, vb)
        P(f"       D (T2.SPARC) at that v*: rms {ph[form]['D_at_fit']['rms']:.4f}, U_med {ph[form]['D_at_fit']['U']:.2f}")
    FR["post_hoc"] = ph
    RES["foot"][f] = FR

P("\n" + FOOTER)
RES["footer"] = FOOTER
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). "\
         "Nothing here is the framework's theory."
json.dump({"banner": BANNER, **RES}, open(os.path.join(HERE, "pa9.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "pa9.out"), "w").write("\n".join(OUT) + "\n")
# kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

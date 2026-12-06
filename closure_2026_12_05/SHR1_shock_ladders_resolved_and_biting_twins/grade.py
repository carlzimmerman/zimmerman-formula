#!/usr/bin/env python3
"""SHK1 grader (FROZEN_CRITERIA.md sections 6 and 7): reads parts_1d.jsonl, work/p1d_*.npz, parts_2d.jsonl, ka.json;
writes grade.json / grade.out. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "work")
LAD1 = (1e-3, 5e-4, 2.5e-4, 1.25e-4)
ROWS = ("b0.8", "b0.4", "m6")


def load(path):
    out = []
    if os.path.exists(path):
        for ln in open(path):
            if ln.strip(): out.append(json.loads(ln))
    return out


def conv(Q, tol, rel):
    """Q = (Q1, Q2, Q3) on the last three grids; returns dict with d12, d23, p, Qinf, ok."""
    if any(q is None for q in Q):
        allnone = all(q is None for q in Q)
        return dict(Q=Q, ok=allnone, note="none on all three" if allnone else "missing on some grid")
    Q1, Q2, Q3 = Q
    d12, d23 = abs(Q1 - Q2), abs(Q2 - Q3)
    T = tol * abs(Q3) if rel else tol
    ok = d23 <= T and (d23 <= 0.8 * d12 or d23 <= T / 5)
    p = float(np.log2(d12 / d23)) if d12 > 0 and d23 > 0 else None
    pc = min(max(p, 0.5), 3.0) if p is not None else 1.0
    Qinf = Q3 + (Q3 - Q2) / (2 ** pc - 1)
    return dict(Q=Q, d12=d12, d23=d23, p=p, Qinf=Qinf, tol=T, ok=bool(ok))


def lead(snap):
    if not snap or not snap["shocks"]: return None
    return max(snap["shocks"], key=lambda x: x["dv"])


def cauchy(row, cl):
    e = {"Pi": [], "v": []}
    for d1, d2 in zip(LAD1[1:-1], LAD1[2:]):
        A = np.load(os.path.join(WORK, f"p1d_{row}_{cl}_{d1:g}.npz")); B = np.load(os.path.join(WORK, f"p1d_{row}_{cl}_{d2:g}.npz"))
        n = min(len(A["r"]), len(B["r"]) // 2)
        rA = A["r"][:n]; rb = B["r"][:2 * n].reshape(n, 2); w = rb ** 2
        Pb = np.sum(B["Pi"][:2 * n].reshape(n, 2) * w, 1) / np.sum(w, 1); vb = B["v"][:2 * n].reshape(n, 2).mean(1)
        assert np.allclose(rb.mean(1), rA, atol=1e-9)
        # region: front (finer grid's) to 1.6
        on = A["Pi"][:n] > 1e-6 * A["Pi"].max()
        i0 = int(np.argmax(on)); sel = slice(i0, n)
        W = rA[sel] ** 2
        e["Pi"].append(float(np.sum(np.abs(A["Pi"][:n][sel] - Pb[sel]) * W) / np.sum(Pb[sel] * W)))
        e["v"].append(float(np.sum(np.abs(A["v"][:n][sel] - vb[sel]) * W) / np.sum(np.abs(vb[sel]) * W)))
    return e


def grade1d(lines):
    P = {(o["row"], o["cl"], o["dr"]): o for o in load(os.path.join(HERE, "parts_1d.jsonl"))}
    res = {}
    for row in ROWS:
        for cl in ("A", "B"):
            if not all((row, cl, d) in P for d in LAD1): continue
            L = [P[(row, cl, d)] for d in LAD1]; L3 = L[1:]
            flags = []
            for o in L[2:]:
                if not o["all_finite"] or not o["ok"]: flags.append(f"non-finite at dr {o['dr']:g}")
                if o["min_Pi_seen"] < -1e-12 * o["maxPi"]: flags.append(f"Pi < 0 ({o['min_Pi_seen']:.1e}) at dr {o['dr']:g}")
                if o["max_charged_speed"] > 5 * o["s0"]: flags.append(f"vacuum runaway (charged speed {o['max_charged_speed']:.3f} > 5 s0) at dr {o['dr']:g}")
                if o["max_transitions"] > 1: flags.append(f"vacuum opens inside (transitions {o['max_transitions']}) at dr {o['dr']:g}")
            Cs = [o["C_end"] for o in L3]
            conc = Cs[1] >= 1.6 * Cs[0] and Cs[2] >= 1.6 * Cs[1]
            if conc: flags.append("CONCENTRATION (J -> 0)")
            Q = {}
            Q["T_half_w"] = conv([o["T_half_w"] for o in L3], 0.01, True)
            for tk in ("t1", "t2"):
                ld = [lead(o["snaps"].get(tk)) for o in L3]
                Q[f"{tk}_r_s"] = conv([x["r"] if x else None for x in ld], 0.005, False)
                Q[f"{tk}_dv"] = conv([x["dv"] if x else None for x in ld], 0.05, True)
                Q[f"{tk}_Pi_ratio"] = conv([x["pi_ratio"] if x else None for x in ld], 0.05, True)
            Q["C_end"] = conv(Cs, 0.05, True)
            try:
                e = cauchy(row, cl)
                for k in ("Pi", "v"):
                    Q[f"L1_{k}"] = dict(e=e[k], ok=bool(e[k][1] <= 0.8 * e[k][0] and e[k][1] <= 0.02),
                                        p=float(np.log2(e[k][0] / e[k][1])) if e[k][1] > 0 else None)
            except FileNotFoundError as ex:
                Q["L1_Pi"] = Q["L1_v"] = dict(ok=False, note=str(ex))
            bad = [k for k, v in Q.items() if not v["ok"]]
            word = ("BREAKS DOWN (" + "; ".join(flags) + ")") if flags else (
                "CONVERGED WEAK SOLUTION" if not bad else "NOT CONVERGED (" + ", ".join(bad) + ")")
            res[(row, cl)] = dict(word=word, Q=Q, flags=flags, third=L[-1]["third"],
                                  third_ladder=[o["third"] for o in L], nshocks_t2=[len(o["snaps"].get("t2", {}).get("shocks", [])) for o in L],
                                  front_end=[o["front_end"] for o in L], C_end_label=L[-1]["C_end_label"],
                                  T_half_w_label=L[-1]["T_half_w_label"], speed=[o["max_charged_speed"] for o in L],
                                  s0=L[-1]["s0"], minPi=[o["min_Pi_seen"] for o in L])
            lines.append(f"1-D {row} closure {cl}: {word}")
            for k, v in Q.items():
                if "Q" in v:
                    lines.append(f"   {k}: grids {['%.6g' % q if q is not None else None for q in v['Q']]} d23 {v.get('d23', float('nan')):.3g} p {v.get('p')} Qinf {v.get('Qinf')} {'ok' if v['ok'] else 'NOT'}")
                else:
                    lines.append(f"   {k}: e12, e23 {v.get('e')} p {v.get('p')} {'ok' if v['ok'] else 'NOT'}")
            lines.append(f"   shocks at t_end per grid {res[(row, cl)]['nshocks_t2']}; front at t_end {['%.5f' % f for f in res[(row, cl)]['front_end']]}; max charged speed {['%.4f' % s for s in res[(row, cl)]['speed']]} (s0 {res[(row, cl)]['s0']:.4f}); min Pi {res[(row, cl)]['minPi']}")
            lines.append(f"   T_half_w label {res[(row, cl)]['T_half_w_label']}; C_end label {res[(row, cl)]['C_end_label']:.4f}; third current (finest) {L[-1]['third']}")
            lines.append(f"   third current ladder dE {[round(o['third']['dE'], 7) for o in L]} dP_defect {[round(o['third']['dP_defect'], 7) for o in L]}")
    # closure comparison
    comp = {}
    for row in ROWS:
        if (row, "A") in res and (row, "B") in res:
            QA, QB = res[(row, "A")]["Q"], res[(row, "B")]["Q"]
            c = {}
            for k in QA:
                a, b = QA[k], QB[k]
                if "Q" not in a or a["Q"][-1] is None or b["Q"][-1] is None: continue
                diff = abs(a["Q"][-1] - b["Q"][-1])
                err = max(a.get("d23", 0), b.get("d23", 0))
                tol = a["tol"]
                c[k] = dict(A=a["Q"][-1], B=b["Q"][-1], diff=diff, rel=diff / max(abs(a["Q"][-1]), 1e-30),
                            word="MATERIALLY DIFFERENT" if (diff > 3 * err and diff > tol) else "NOT DISTINGUISHED")
            comp[row] = c
            lines.append(f"Closures compared, {row}:")
            for k, v in c.items():
                lines.append(f"   {k}: A {v['A']:.6g} B {v['B']:.6g} diff {v['diff']:.3g} ({100 * v['rel']:.2f} %) -> {v['word']}")
    return {f"{k[0]}_{k[1]}": v for k, v in res.items()}, comp


RAD = ((2e-3, 64), (1e-3, 64), (5e-4, 64)); ANG = ((1e-3, 32), (1e-3, 64), (1e-3, 128))
RAD_M6 = ((4e-3, 64), (2e-3, 64), (1e-3, 64)); ANG_M6 = ((2e-3, 32), (2e-3, 64), (2e-3, 128))   # DEPARTURES D1


def grade2d(lines):
    P = {}
    for o in load(os.path.join(HERE, "parts_2d.jsonl")):
        P[tuple(o["key"])] = o
    out = {}

    def word_for(row, cl, geom, eps, variant):
        lad = {}
        for nm, grids in (("radial", RAD_M6 if row == "m6" else RAD), ("angular", ANG_M6 if row == "m6" else ANG)):
            L = [P.get((row, cl, geom, eps, d, n, variant)) for d, n in grids]
            if any(x is None for x in L): return None
            lad[nm] = L
        flags, notes = [], []
        unb = False
        for nm, L in lad.items():
            for o in L:
                if not o["flags"]["finite"] or not o["ok"]:
                    if variant != "graded": unb = True
                    elif o in L[1:]: flags.append(f"non-finite ({nm} dr {o['dr']:g} nth {o['nth']})")
                    continue
                if o in L[1:]:
                    f = o["flags"]
                    if f["minPi"] < -1e-12: flags.append(f"Pi < 0 ({nm}, {o['dr']:g}/{o['nth']})")
                    if f["charged_speed"] > 5 * o["s0"]: flags.append(f"vacuum runaway ({nm}, {o['dr']:g}/{o['nth']}, {f['charged_speed']:.3f})")
                    if f["max_tr"] > 1: flags.append(f"vacuum opens ({nm}, {o['dr']:g}/{o['nth']}, transitions {f['max_tr']})")
                if o.get("G_ns") is not None and o["G_ns"] > 100: unb = True
            G = [o.get("G_ns") for o in L]
            if all(g is not None for g in G) and G[1] >= 1.5 * G[0] and G[2] >= 1.5 * G[1]: unb = True
        sym = []
        if geom == "l2":
            for nm, L in lad.items():
                for o in L:
                    if o.get("P1_front_over_eps") is not None and abs(o["P1_front_over_eps"]) > 1e-6: sym.append(f"{nm} {o['dr']:g}/{o['nth']}: P1/eps {o['P1_front_over_eps']:.1e}")
        K = [o.get("K") for o in lad["angular"]]
        gridmode = all(k is not None for k in K) and K[2] >= 0.8 * K[1] and K[2] >= 1e-4
        Qs = {}
        for nm, L in lad.items():
            if all(o.get("G_ns") is not None for o in L):
                Qs[f"{nm}_G_ns"] = conv([o["G_ns"] for o in L], 0.10, True)
                Qs[f"{nm}_G_F"] = conv([o["G_F"] for o in L], 0.1, False)
                Qs[f"{nm}_S_l"] = conv([o["S_l"] for o in L], 0.1, False)
        if sym and variant == "graded": w = "NOT GRADED (SYMMETRY: " + "; ".join(sym) + ")"
        elif flags and variant == "graded": w = "BREAKS DOWN (" + "; ".join(flags) + ")"
        elif unb: w = "UNBOUNDED"
        elif not gridmode and Qs and all(v["ok"] for v in Qs.values()): w = "BOUNDED AND CONVERGED"
        else:
            w = "BOUNDED, NOT CONVERGED (" + ", ".join([k for k, v in Qs.items() if not v["ok"]] + (["GRID MODE"] if gridmode else [])) + ")"
        return dict(word=w, Q=Qs, K=K, gridmode=bool(gridmode), sym=sym, flags=flags,
                    raw={nm: [dict(dr=o["dr"], nth=o["nth"], G_ns=o.get("G_ns"), G_F=o.get("G_F"), S_l=o.get("S_l"),
                                   K=o.get("K"), S_mean=o.get("S_mean"), rays=o.get("rays_with_shock"), P1=o.get("P1_front_over_eps"),
                                   speed=o["flags"]["charged_speed"], wall=o["wall"]) for o in L] for nm, L in lad.items()})
    for row in ROWS:
        for cl in ("A", "B"):
            for geom in ("l1", "l2"):
                w = word_for(row, cl, geom, 0.1, "graded")
                if w is None: continue
                out[f"{row}_{cl}_{geom}"] = w
                lines.append(f"2-D {row} {cl} {geom} eps 0.1: {w['word']}")
                for nm, L in w["raw"].items():
                    lines.append(f"   {nm}: " + "; ".join(f"({x['dr']:g},{x['nth']}) G_ns {x['G_ns']} G_F {x['G_F']} S_l {x['S_l']} K {x['K']} S_mean {x['S_mean']} rays {x['rays']} P1 {x['P1']}" for x in L))
                lines.append(f"   GRID MODE flag {w['gridmode']} (K angular {w['K']})")
                dm = 2e-3 if row == "m6" else 1e-3
                o5 = P.get((row, cl, geom, 0.05, dm, 64, "graded")); o10 = P.get((row, cl, geom, 0.1, dm, 64, "graded"))
                if o5 and o10 and o5.get("G_ns") and o10.get("G_ns"):
                    lines.append(f"   linearity (information): G_ns eps 0.05 {o5['G_ns']:.4g} vs eps 0.1 {o10['G_ns']:.4g}; G_F {o5['G_F']:.4g} vs {o10['G_F']:.4g}")
    tw = {}
    for v in ("tEOS", "tGRID", "cSEED", "tEOS2", "tGRID2"):
        w = word_for("b0.8", "A", "l2", 0.1, v)
        if w is None: continue
        tw[v] = w
        lines.append(f"Twin {v}: {w['word']}; GRID MODE flag {w['gridmode']} (K angular {w['K']})")
    bite = None
    if len(tw) == 3:
        bite = tw["tEOS"]["word"] == "UNBOUNDED" and tw["tGRID"]["gridmode"] and not tw["cSEED"]["gridmode"]
        lines.append(f"Twins bite: {bite}")
    sph = []
    for row in ROWS:
        for cl in ("A", "B"):
            o = P.get((row, cl, "sph", 0.0, 1e-3, 64, "graded"))
            if o: sph.append((row, cl, o.get("nonsph_end"), o.get("max_vt"))); lines.append(f"2-D sphere {row} {cl}: non-spherical part at t_end {o.get('nonsph_end')} max v_theta {o.get('max_vt')}")
    return out, tw, bite


if __name__ == "__main__":
    lines = []
    ka = json.load(open(os.path.join(HERE, "ka.json")))
    lines.append(f"Known answers: {ka['word1']}; {ka['word2']}")
    r1, comp = grade1d(lines)
    r2, tw, bite = grade2d(lines)
    json.dump(dict(ka=ka, one_d=r1, closures=comp, two_d=r2, twins=tw, twins_bite=bite), open(os.path.join(HERE, "grade.json"), "w"),
              indent=1, default=str)
    open(os.path.join(HERE, "grade.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

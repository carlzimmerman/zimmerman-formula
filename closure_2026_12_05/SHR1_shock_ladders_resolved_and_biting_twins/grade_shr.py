#!/usr/bin/env python3
"""SHR1 grader (FROZEN_CRITERIA.md sections 3-5). Reads parts_1d.jsonl, work/p1d_t2_*.npz, parts_tw.jsonl,
parts_2d.jsonl, kas.json; writes grade_shr.json / grade_shr.out. Parts: `1d`, `tw`, `2d` or `all`.
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shr_detect as D
import grade as G1          # SHK1's grader (copy): its conv rule, printed beside as information

WORK = os.path.join(HERE, "work")
LAD = (2.5e-4, 1.25e-4, 6.25e-5, 3.125e-5, 1.5625e-5)
ROWS = ("b0.8", "b0.4", "m6")
OFFS = (0.005, 0.010, 0.020, 0.040)
TOL = dict(dv=(0.05, True), r=(0.005, False), dPi=(0.02, False), t_det=(1e-3, False), T_half_w=(0.01, True),
           C_end=(0.05, True))
BL2D3 = {"m6": 0.225545, "b0.8": 0.063, "b0.4": 0.037}


def load(path):
    out = []
    if os.path.exists(path):
        for ln in open(path):
            if ln.strip(): out.append(json.loads(ln))
    return out


def lead_rec(recs):
    """recs: list of shocks_x dicts (snaps) or [r, d12, dv, dPi] lists; lead by d12."""
    if not recs: return None
    if isinstance(recs[0], dict):
        x = max(recs, key=lambda z: z["d12"]); return dict(r=x["r"], d12=x["d12"], dv=x["dv"], dPi=x["dPi_rel"])
    x = max(recs, key=lambda z: z[1]); return dict(r=x[0], d12=x[1], dv=x[2], dPi=x[3])


def track(o):
    """the leading shock at t_end tracked back (|dr| <= 0.003 per output); returns list of (t, r, dv) oldest first."""
    ser = o["shocks"]
    last = ser[-1]
    if len(last) < 2: return []
    cur = max(last[1:], key=lambda z: z[1])
    tr = [(last[0], cur[0], cur[2], cur[3])]
    for ent in reversed(ser[:-1]):
        c = [z for z in ent[1:] if abs(z[0] - tr[-1][1]) <= 0.003]
        if not c: break
        z = min(c, key=lambda q: abs(q[0] - tr[-1][1]))
        tr.append((ent[0], z[0], z[2], z[3]))
    return tr[::-1]


def per_run(o):
    out = {}
    tr = track(o)
    out["t_det"] = tr[0][0] if tr else None
    out["track_len"] = len(tr)
    for lab in ("t1", "t2"):
        L = lead_rec(o["snaps"][lab]["x"])
        out[f"{lab}_r"] = L["r"] if L else None; out[f"{lab}_dv"] = L["dv"] if L else None; out[f"{lab}_dPi"] = L["dPi"] if L else None
        out[f"{lab}_shk1"] = max(o["snaps"][lab]["shk1"], key=lambda z: z["dv"]) if o["snaps"][lab]["shk1"] else None
    for D_ in OFFS:
        out[f"D{D_}_r"] = out[f"D{D_}_dv"] = None
        if tr and tr[0][0] + D_ <= o["t_end"] + 1e-9:
            ts = np.array([x[0] for x in tr]); k = int(np.argmin(np.abs(ts - (tr[0][0] + D_))))
            if abs(ts[k] - (tr[0][0] + D_)) <= 0.6e-4:
                out[f"D{D_}_r"], out[f"D{D_}_dv"] = tr[k][1], tr[k][2]
    out["T_half_w"] = o["T_half_w"]; out["C_end"] = o["C_end"]
    return out


def cauchy(row, cl, rungs):
    e = {"Pi": [], "v": []}
    for d1, d2 in zip(rungs[:-1], rungs[1:]):
        A = np.load(os.path.join(WORK, f"p1d_t2_{row}_{cl}_{d1:g}.npz")); B = np.load(os.path.join(WORK, f"p1d_t2_{row}_{cl}_{d2:g}.npz"))
        n = min(len(A["r"]), len(B["r"]) // 2)
        rA = A["r"][:n]; rb = B["r"][:2 * n].reshape(n, 2); w = rb ** 2
        Pb = np.sum(B["Pi"][:2 * n].reshape(n, 2) * w, 1) / np.sum(w, 1); vb = B["v"][:2 * n].reshape(n, 2).mean(1)
        on = A["Pi"][:n] > 1e-6 * A["Pi"].max(); i0 = int(np.argmax(on)); sel = slice(i0, n); W = rA[sel] ** 2
        e["Pi"].append(float(np.sum(np.abs(A["Pi"][:n][sel] - Pb[sel]) * W) / np.sum(Pb[sel] * W)))
        e["v"].append(float(np.sum(np.abs(A["v"][:n][sel] - vb[sel]) * W) / np.sum(np.abs(vb[sel]) * W)))
    return e


def fmt(x, n=6):
    return None if x is None else float(f"{x:.{n}g}")


def grade1d(lines):
    P = {(o["row"], o["cl"], o["dr"]): o for o in load(os.path.join(HERE, "parts_1d.jsonl"))}
    res, comp = {}, {}
    for row in ROWS:
        for cl in ("A", "B"):
            have = [d for d in LAD if (row, cl, d) in P]
            if len(have) < len(LAD):
                lines.append(f"1-D {row} {cl}: LADDER UNFINISHED (rungs present {have})"); continue
            L = [P[(row, cl, d)] for d in LAD]; R = [per_run(o) for o in L]
            flags = []
            for o in L[-2:]:
                if not o["all_finite"] or not o["ok"]: flags.append(f"non-finite at dr {o['dr']:g}")
                if o["min_Pi_seen"] < -1e-12 * o["maxPi"]: flags.append(f"Pi < 0 ({o['min_Pi_seen']:.1e}) at dr {o['dr']:g}")
                if o["max_charged_speed"] > 5 * o["s0"]: flags.append(f"vacuum runaway ({o['max_charged_speed']:.3f}) at dr {o['dr']:g}")
                if o["max_transitions"] > 1: flags.append(f"vacuum opens (transitions {o['max_transitions']}) at dr {o['dr']:g}")
            Cs = [o["C_end"] for o in L[-3:]]
            if Cs[1] >= 1.6 * Cs[0] and Cs[2] >= 1.6 * Cs[1]: flags.append("CONCENTRATION")
            Q = {}
            Q["t_det"] = D.conv([r["t_det"] for r in R], *TOL["t_det"])
            for lab in ("t1", "t2"):
                for q in ("r", "dv", "dPi"):
                    Q[f"{lab}_{q}"] = D.conv([r[f"{lab}_{q}"] for r in R], *TOL[q])
            for D_ in OFFS:
                vals = [r[f"D{D_}_dv"] for r in R]
                if all(v is None for v in vals[-3:]) and all(r["t_det"] is not None and r["t_det"] + D_ > o["t_end"] for r, o in zip(R[-3:], L[-3:])):
                    continue          # beyond t_end on the three finest rungs: not read
                Q[f"tdet+{D_}_dv"] = D.conv(vals, *TOL["dv"])
                Q[f"tdet+{D_}_r"] = D.conv([r[f"D{D_}_r"] for r in R], *TOL["r"])
            Q["T_half_w"] = D.conv([r["T_half_w"] for r in R], *TOL["T_half_w"])
            Q["C_end"] = D.conv([r["C_end"] for r in R], *TOL["C_end"])
            try:
                e = cauchy(row, cl, LAD[-3:])
                for k in ("Pi", "v"):
                    Q[f"L1_{k}"] = dict(e=e[k], ok=bool(e[k][1] <= 0.8 * e[k][0] and e[k][1] <= 0.02),
                                        p=float(np.log2(e[k][0] / e[k][1])) if e[k][1] > 0 else None)
            except FileNotFoundError as ex:
                Q["L1_Pi"] = Q["L1_v"] = dict(ok=False, note=str(ex))
            bad = [k for k, v in Q.items() if not v["ok"]]
            word = ("BREAKS DOWN (" + "; ".join(flags) + ")") if flags else ("CONVERGED" if not bad else "NOT CONVERGED (" + ", ".join(bad) + ")")
            # SHK1's frozen lines on this lane's three finest rungs (information)
            s1 = {}
            L3 = L[-3:]
            s1["T_half_w"] = G1.conv([o["T_half_w"] for o in L3], 0.01, True)
            for lab in ("t1", "t2"):
                ld = [max(o["snaps"][lab]["shk1"], key=lambda z: z["dv"]) if o["snaps"][lab]["shk1"] else None for o in L3]
                s1[f"{lab}_r_s"] = G1.conv([x["r"] if x else None for x in ld], 0.005, False)
                s1[f"{lab}_dv"] = G1.conv([x["dv"] if x else None for x in ld], 0.05, True)
                s1[f"{lab}_Pi_ratio"] = G1.conv([x["pi_ratio"] if x else None for x in ld], 0.05, True)
            s1["C_end"] = G1.conv(Cs, 0.05, True)
            s1bad = [k for k, v in s1.items() if not v["ok"]]
            res[(row, cl)] = dict(word=word, Q=Q, flags=flags, shk1_lines=s1, shk1_failing=s1bad,
                                  speed=[o["max_charged_speed"] for o in L], s0=L[-1]["s0"], tr=[o["max_transitions"] for o in L],
                                  minPi=[o["min_Pi_seen"] for o in L], front_end=[o["front_end"] for o in L],
                                  track_len=[r["track_len"] for r in R], dE=[o["dE"] for o in L], cpu=[o["cpu"] for o in L])
            lines.append(f"1-D {row} closure {cl}: {word}")
            for k, v in Q.items():
                if "Q" in v:
                    lines.append(f"   {k}: rungs {[fmt(q) for q in v['Q']]} | d23 {fmt(v.get('d23'), 3)} p {fmt(v.get('p'), 3)} E {fmt(v.get('E'), 3)} tol {fmt(v.get('tol'), 3)} Qinf {fmt(v.get('Qinf'))} orders {[fmt(p, 3) for p in v.get('orders', [])]} -> {'CONVERGES' if v['ok'] else 'NOT'}" + (f" ({v['note']})" if 'note' in v else ""))
                else:
                    lines.append(f"   {k}: e12, e23 {[fmt(x, 3) for x in v.get('e', [])]} p {fmt(v.get('p'), 3)} -> {'CONVERGES' if v['ok'] else 'NOT'}")
            lines.append(f"   flags: {flags or 'none'}; charged speed {[fmt(s, 4) for s in res[(row, cl)]['speed']]} (5 s0 = {5 * L[-1]['s0']:.3f}); transitions {res[(row, cl)]['tr']}; min Pi {[fmt(m, 2) for m in res[(row, cl)]['minPi']]}")
            lines.append(f"   t_det against BL2D3 {BL2D3[row]} ({'MOC' if row == 'm6' else 'second C- breaking, single rung'}); track lengths {res[(row, cl)]['track_len']}")
            lines.append(f"   SHK1's frozen lines on these rungs (information): " + "; ".join(f"{k} {[fmt(q, 5) for q in v['Q']]} {'ok' if v['ok'] else 'NOT'}" for k, v in s1.items()))
    for row in ROWS:
        if (row, "A") in res and (row, "B") in res:
            QA, QB = res[(row, "A")]["Q"], res[(row, "B")]["Q"]
            c = {}
            for k in QA:
                a, b = QA[k], QB.get(k)
                if b is None or "Qinf" not in a or "Qinf" not in b or a.get("E") is None or b.get("E") is None: continue
                diff = abs(a["Qinf"] - b["Qinf"])
                c[k] = dict(A=a["Qinf"], B=b["Qinf"], diff=diff, rel_to_B=(a["Qinf"] - b["Qinf"]) / b["Qinf"] if b["Qinf"] else None,
                            word="MATERIALLY DIFFERENT" if (diff > 3 * (a["E"] + b["E"]) and diff > a["tol"]) else "NOT DISTINGUISHED",
                            both_converge=bool(a["ok"] and b["ok"]))
            comp[row] = c
            lines.append(f"Closures compared at Richardson values, {row}:")
            for k, v in c.items():
                lines.append(f"   {k}: A {v['A']:.6g} B {v['B']:.6g} (A - B)/B {100 * v['rel_to_B']:+.2f} % -> {v['word']}" + ("" if v["both_converge"] else " (not converged in both)"))
    words = [v["word"] for v in res.values()]
    if len(res) < 6: lw = "NOT DECIDED (LADDER UNFINISHED)"
    elif any(w.startswith("BREAKS") for w in words): lw = "BREAKS DOWN"
    elif all(w == "CONVERGED" for w in words): lw = "CONVERGED"
    else: lw = "NOT CONVERGED (" + ", ".join(f"{k[0]} {k[1]}" for k, v in res.items() if v["word"] != "CONVERGED") + ")"
    lines.append(f"1-D LANE WORD: {lw}")
    return {f"{k[0]}_{k[1]}": v for k, v in res.items()}, comp, lw


# ------------------------------------------------------------------------------------------------ 2-D
RADF = ((1e-3, 64), (5e-4, 64), (2.5e-4, 64)); ANGF = ((1e-3, 64), (1e-3, 128), (1e-3, 256))
RADM = ((2e-3, 64), (1e-3, 64), (5e-4, 64)); ANGM = ((2e-3, 64), (2e-3, 128), (2e-3, 256))


def ladders(row):
    return (("radial", RADM if row == "m6" else RADF), ("angular", ANGM if row == "m6" else ANGF))


def fired(o, with_guard=True):
    f = [k for k in o["fired"] if with_guard or k != "F5"]
    return f


def grade_tw(lines):
    T = {tuple(o["key"]): o for o in load(os.path.join(HERE, "parts_tw.jsonl"))}
    runs = sorted(set(ANGF) | set(RADF))
    out = {}
    for v in ("tEOS2", "tGRID2", "cSEED"):
        for cl in ("A", "B"):
            L = [T.get(("b0.8", cl, "l2", 0.1, d, n, v)) for d, n in runs]
            if any(x is None for x in L):
                out[(v, cl)] = dict(complete=False); lines.append(f"{v} {cl}: incomplete ({sum(x is not None for x in L)}/5)"); continue
            allf = [bool(fired(o)) for o in L]; flagf = [bool(fired(o, False)) for o in L]
            out[(v, cl)] = dict(complete=True, fires_all=all(allf), fires_flags_all=all(flagf), fires_any=any(allf),
                                runs=[dict(dr=o["dr"], nth=o["nth"], fired=o["fired"], stopped=o["stopped"], speed=o["speed_max"],
                                           tr=o["tr_max"], guard=o["guard_max"], minPi=o["minPi"], G_ns=o.get("G_ns", o.get("G_ns_at_stop")),
                                           K=o.get("K", o.get("K_at_stop")), cpu=o["cpu"]) for o in L])
            lines.append(f"{v} {cl}: fires on {sum(allf)}/5 runs (F1-F4 alone {sum(flagf)}/5)")
            for x in out[(v, cl)]["runs"]:
                lines.append(f"   ({x['dr']:g}, {x['nth']}): fired {x['fired']} stopped {x['stopped']}; speed {x['speed']:.3g} transitions {x['tr']} guard {x['guard']:.1e} min Pi {x['minPi']:.1e}; G_ns {fmt(x['G_ns'], 4)} K {fmt(x['K'], 3)}")
    hom = [o for o in T.values() if o["variant"] == "cHOM"]
    homok = len(hom) == 4 and not any(fired(o, False) for o in hom)
    for o in hom:
        lines.append(f"cHOM {o['cl']} ({o['dr']:g}, {o['nth']}): fired {o['fired']}; error vs exact {o.get('hom_err'):.2e}; speed {o['speed_max']:.3f}")
    bite = {v: all(out.get((v, c), {}).get("fires_all", False) for c in ("A", "B")) for v in ("tEOS2", "tGRID2")}
    bite_l1 = {v: all(out.get((v, c), {}).get("fires_flags_all", False) for c in ("A", "B")) for v in ("tEOS2", "tGRID2")}
    ctrl = {"cSEED": all(out.get(("cSEED", c), {}).get("complete", False) and not out[("cSEED", c)]["fires_any"] for c in ("A", "B")),
            "cHOM": homok}
    lines.append(f"TWINS BITE: {bite}; through F1-F4 alone (l1): {bite_l1}; CONTROLS CLEAN: {ctrl}")
    return {f"{k[0]}_{k[1]}": v for k, v in out.items()}, bite, bite_l1, ctrl


def grade2d(lines, bite, bite_l1, ctrl):
    P = {tuple(o["key"]): o for o in load(os.path.join(HERE, "parts_2d.jsonl"))}
    out = {}
    for row in ROWS:
        for cl in ("A", "B"):
            for geom in ("l1", "l2"):
                lad = {}
                missing = []
                for nm, grids in ladders(row):
                    L = [P.get((row, cl, geom, 0.1, d, n, "graded")) for d, n in grids]
                    missing += [f"{nm} ({d:g}, {n})" for (d, n), o in zip(grids, L) if o is None]
                    lad[nm] = L
                if missing:
                    out[(row, cl, geom)] = dict(word="NOT DECIDED (LADDER UNFINISHED: " + ", ".join(missing) + ")")
                    lines.append(f"2-D {row} {cl} {geom}: {out[(row, cl, geom)]['word']}"); continue
                fl = []
                for nm, L in lad.items():
                    for o in L[1:]:
                        for k in o["fired"]: fl.append(f"{k} ({nm} {o['dr']:g}/{o['nth']} at t {o['fired'][k]})")
                Qs = {}
                for nm, L in lad.items():
                    ok_end = all("G_ns" in o for o in L)
                    Qs[f"{nm}_G_ns"] = D.conv([o.get("G_ns") for o in L], 0.10, True)
                    Qs[f"{nm}_G_F"] = D.conv([o.get("G_F") for o in L], 0.1, False)
                    Qs[f"{nm}_S_l"] = D.conv([o.get("S_l") for o in L], 0.1, False)
                K = [o.get("K") for o in lad["angular"]]
                gm = all(k is not None for k in K) and K[2] >= 0.8 * K[1] and K[2] >= 1e-4
                if fl: w = "BREAKS DOWN (" + "; ".join(fl) + ")"
                elif not gm and all(v["ok"] for v in Qs.values()): w = "BOUNDED AND CONVERGED"
                else: w = "BOUNDED, NOT CONVERGED (" + ", ".join([k for k, v in Qs.items() if not v["ok"]] + (["GRID MODE"] if gm else [])) + ")"
                # SHK1's frozen section 7 lines on these ladders (information)
                s1 = {}
                for nm, L in lad.items():
                    s1[f"{nm}_G_ns"] = G1.conv([o.get("G_ns") for o in L], 0.10, True)["ok"]
                    s1[f"{nm}_G_F"] = G1.conv([o.get("G_F") for o in L], 0.1, False)["ok"]
                    s1[f"{nm}_S_l"] = G1.conv([o.get("S_l") for o in L], 0.1, False)["ok"]
                out[(row, cl, geom)] = dict(word=w, Q=Qs, K=K, gridmode=bool(gm), flags=fl, shk1_lines_ok=s1,
                                            raw={nm: [dict(dr=o["dr"], nth=o["nth"], G_ns=o.get("G_ns"), G_F=o.get("G_F"), S_l=o.get("S_l"),
                                                           K=o.get("K"), S_mean=o.get("S_mean"), guard=o["guard_max"], speed=o["speed_max"],
                                                           tr=o["tr_max"], minPi=o["minPi"], cpu=o["cpu"]) for o in L] for nm, L in lad.items()})
                lines.append(f"2-D {row} {cl} {geom} eps 0.1: {w}")
                for nm, L in out[(row, cl, geom)]["raw"].items():
                    lines.append(f"   {nm}: " + "; ".join(f"({x['dr']:g},{x['nth']}) G_ns {fmt(x['G_ns'], 5)} G_F {fmt(x['G_F'], 4)} S_l {fmt(x['S_l'], 4)} K {fmt(x['K'], 3)} speed {x['speed']:.3f} tr {x['tr']} guard {x['guard']:.0e}" for x in L))
                for k, v in Qs.items():
                    lines.append(f"   {k}: {[fmt(q, 5) for q in v['Q']]} p {fmt(v.get('p'), 3)} E {fmt(v.get('E'), 3)} Qinf {fmt(v.get('Qinf'), 5)} -> {'CONVERGES' if v['ok'] else 'NOT'}")
                lines.append(f"   GRID MODE {gm} (K angular {[fmt(k, 3) for k in K]}); SHK1's lines (information): {s1}")
    words = {k: v["word"] for k, v in out.items()}
    blind = [v for v, b in bite.items() if not b] + [k for k, c in ctrl.items() if not c]
    blind_l1 = [v for v, b in bite_l1.items() if not b]
    if blind: lw = "NOT DECIDED (TWIN BLIND: " + ", ".join(blind) + ")"
    elif len(out) < 12 or any(w.startswith("NOT DECIDED") for w in words.values()): lw = "NOT DECIDED (LADDER UNFINISHED)"
    elif any(w.startswith("BREAKS") for w in words.values()): lw = "BREAKS DOWN"
    elif blind_l1: lw = "NOT DECIDED (TWIN BLIND, l1: " + ", ".join(blind_l1) + ")"
    elif all(w == "BOUNDED AND CONVERGED" for w in words.values()): lw = "BOUNDED AND CONVERGED"
    else: lw = "BOUNDED, NOT CONVERGED (" + ", ".join(" ".join(k) for k, w in words.items() if w != "BOUNDED AND CONVERGED") + ")"
    lines.append(f"2-D LANE WORD: {lw}")
    return {"_".join(k): v for k, v in out.items()}, lw


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    lines = []
    if os.path.exists(os.path.join(HERE, "kas.json")):
        k = json.load(open(os.path.join(HERE, "kas.json")))
        lines.append(f"Known answers all hold: {k['all_hold']}; all mutation twins bite: {k['all_twins_bite']}")
    o = {}
    if part in ("1d", "all"):
        o["one_d"], o["closures"], o["lane_1d"] = grade1d(lines)
    if part in ("tw", "2d", "all"):
        o["twins"], bite, bite_l1, ctrl = grade_tw(lines); o["bite"], o["bite_l1"], o["controls"] = bite, bite_l1, ctrl
    if part in ("2d", "all"):
        o["two_d"], o["lane_2d"] = grade2d(lines, bite, bite_l1, ctrl)
    suf = "" if part == "all" else "_" + part
    json.dump(o, open(os.path.join(HERE, f"grade_shr{suf}.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, f"grade_shr{suf}.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

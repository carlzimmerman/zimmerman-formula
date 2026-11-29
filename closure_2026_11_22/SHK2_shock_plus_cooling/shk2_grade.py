#!/usr/bin/env python3
"""SHK2 grader (FROZEN_CRITERIA.md sections 2-4): known answers, per-cell grade at t0, point words, lane words, the
cluster-like cell, MUTATE. Cell definitions are SHK1's Part C (copied from shk1_grade.py) plus the over-concentration
check (central excess CE, cold unswitched fraction f_cu). Usage: python3 -I -B shk2_grade.py [BEST_FROM_FILE]
-> shk2_grade.out / .json. Units G = a0 = M_b = 1 (v_f = 1). Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
import shk2_fluid as F                                                                  # noqa: E402

GAM = F.GAM; FOOT = ("canonical", "alt"); MASSES = (9.4, 10.45); KS = (2, 3)
GRID = [(c, n) for c in (0.3, 1.0, 3.0, 10.0) for n in (3, 5)]
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); G_SI = 6.674e-11; MSUN = 1.98847e30
TESTS = ("settled", "in_band", "layout_ok", "f_held_ok", "T2_ok")
SHK1 = json.load(open(os.path.join(REPO, "closure_2026_11_22", "SHK1_shock_heat_pays_switch", "shk1_grade_S1.json")))


def vf_kms(fo, lM): return (G_SI * 10**lM * MSUN * A0[fo]) ** 0.25 / 1e3
def ctag(c, n, mask="all"): return "nocool" if c is None else ("c%gn%g" % (float(c), float(n)) + ("_mc" if mask == "unswitched" else ""))


def load(arm, fo, lM, tagc, N=400, rundir="runs"):
    t = f"{arm}_{fo}_{lM:g}_N{N}_{tagc}"
    pz = os.path.join(HERE, rundir, t + ".npz"); pj = os.path.join(HERE, rundir, t + ".json")
    if not (os.path.exists(pz) and os.path.exists(pj)):
        return None
    return dict(np.load(pz, allow_pickle=True)), json.load(open(pj))


def cellgrade(z, j, k):
    cell = j["cell"]; Rk = cell[f"x_k{k}"]; dem = cell[f"demand{k}"]
    r = z["r"]; rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl); dM = z["dM"]; Qc = float(z["Qc"]); cum = np.cumsum(dM)
    Qrc = np.interp(rc, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum])); gz = (F.Mb(rc) + Qrc) / rc**2
    e = z["e"]; v = z["v"]; H = z["H"]
    vz = 0.5 * (v + np.concatenate([[0.0], v[:-1]]))
    inside = rc <= Rk
    den = float(np.sum(dM[inside] * rc[inside] * gz[inside]))
    Skin = float(math.sqrt(np.sum(dM[inside] * vz[inside]**2) / den)) if den > 0 else float("nan")
    Ds = z[f"D{k}s"]
    Dsd = float(np.std(Ds)) if Ds.size else float("nan"); Dmean = float(np.mean(Ds)) if Ds.size else float("nan")
    Qint = lambda R: float(np.interp(R, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum])))
    Dk = Qint(Rk) / dem
    settled = bool(Skin <= 0.10 and Ds.size > 0 and Dsd <= 0.05 * Dmean)
    rr = np.geomspace(0.1 * Rk, Rk, 20)
    Qr = np.interp(rr, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum]))
    layout = float(np.median(np.abs(np.log10((F.Mb(rr) + Qr) / rr**2 / F.glaw(rr)))))
    tot_in = Qc + float(np.sum(dM[inside]))
    fheld = float(np.sum(H[inside] * dM[inside]) / tot_in)
    hsel = (H > 0.5) & (rc >= 0.1 * Rk) & (rc <= Rk)
    fp = float(np.median(np.abs(z["apres"][hsel]) / np.abs(z["gnode"][hsel]))) if hsel.any() else float("nan")
    hot = (GAM - 1) * e >= 0.05 * rc * gz
    Rhot = float(rc[hot].max()) if hot.any() else 0.0
    heldq = float(np.sum(H * dM)); eres = float(np.sum(H * dM * e) / heldq) if heldq > 0 else float("nan")
    CE = Qint(0.2 * Rk) / float(F.Qlaw(0.2 * Rk))
    fcu = float(np.sum(dM[inside & (H < 0.5) & (~hot)]) / tot_in)
    ev_ok = (j["arm"] == "m1") or (j["event_rel"] <= 1e-8)
    evaluable = bool(j["status"] == "done" and j["clip_frac"] <= 0.01 and ev_ok and j["drift_rel"] <= 0.02)
    c = dict(k=k, R_k=Rk, status=j["status"], t_over_t0=j["t"] / j["t0"], clip_frac=j["clip_frac"], S_kin=Skin, D_k=Dk,
             D_last_mean=Dmean, D_last_sd=Dsd, settled=settled, in_band=bool(0.794 <= Dk <= 1.26), layout_dex=layout,
             layout_ok=bool(layout <= 0.054), f_held=fheld, f_held_ok=bool(fheld >= 0.794), T2_fp=fp,
             T2_ok=bool(fp == fp and fp <= 0.132), CE=CE, OC=bool(Dk > 1.26 or CE > 1.26), f_cold_unswitched=fcu,
             R_hot_over_Rta=Rhot / cell["x_ta"], R_hot_over_Rk=Rhot / Rk, W_switch=j["W_switch"], U_end=j["U"],
             E_rad=j.get("E_rad", 0.0), held_charge=heldq, residual_e_per_held=eres, event_rel=j["event_rel"],
             drift_rel=j["drift_rel"], n_events=j["n_events"], evaluable=evaluable, seconds=j["seconds"])
    c["passes"] = int(sum(bool(c[t]) for t in TESTS))
    return c


def cells_of(arm, fo, masses, tagc, N=400, rundir="runs"):
    out = []
    for lM in masses:
        L = load(arm, fo, lM, tagc, N, rundir)
        if L is None:
            out.append(dict(logMb=lM, missing=True, evaluable=False)); continue
        z, j = L
        for k in KS:
            c = cellgrade(z, j, k); c["logMb"] = lM; out.append(c)
    return out


def point_word(cells):
    if any(c.get("missing") for c in cells):
        return "MISSING"
    if not all(c["evaluable"] for c in cells):
        return "NOT EVALUABLE"
    if not all(c["settled"] for c in cells):
        return "DOES NOT SETTLE"
    if any(c["OC"] for c in cells):
        return "OVER-CONCENTRATES"
    if not all(c["in_band"] and c["layout_ok"] and c["f_held_ok"] and c["T2_ok"] for c in cells):
        return "COOLED BUT OFF THE LAYOUT"
    return "ON THE LAW"


def best_point(pts):
    """pts: {(c,n): cells}; evaluable points ranked by passes, then smaller largest layout, smaller c, smaller n."""
    ev = [(p, cs) for p, cs in pts.items() if all(c.get("evaluable") for c in cs) and not any(c.get("missing") for c in cs)]
    if not ev:
        return None
    ev.sort(key=lambda pc: (-sum(c["passes"] for c in pc[1]), max(c["layout_dex"] for c in pc[1]), pc[0][0], pc[0][1]))
    return ev[0][0]


def fmt(c, fo, lM, cp=None):
    if c.get("missing"):
        return f"    [{fo} {lM}] run missing"
    s = (f"    [{fo} {c['logMb']} k{c['k']}] {c['status']} (t/t0 {c['t_over_t0']:.3f}): S_kin {c['S_kin']:.3f} D_k {c['D_k']:.3f} "
         f"(sd/mean {c['D_last_sd'] / c['D_last_mean'] if c['D_last_mean'] == c['D_last_mean'] and c['D_last_mean'] else float('nan'):.3f}) "
         f"settled {c['settled']} | layout {c['layout_dex']:.3f} | f_held {c['f_held']:.3f} | T2 {c['T2_fp']:.3f} | CE {c['CE']:.2f} "
         f"f_cu {c['f_cold_unswitched']:.2f} OC {c['OC']} | R_hot/R_ta {c['R_hot_over_Rta']:.2f} (/R_k {c['R_hot_over_Rk']:.2f}) | "
         f"W_sw {c['W_switch']:.2f} U {c['U_end']:.2f} E_rad {c['E_rad']:.2f} e_res/held {c['residual_e_per_held']:.3f} | "
         f"event {c['event_rel']:.1e} drift {c['drift_rel']:.1e} clip {c['clip_frac']:.1e} | passes {c['passes']}/5"
         + (f" | c_psi = {cp * vf_kms(fo, c['logMb']):.0f} km/s" if cp else ""))
    return s


def main():
    OUT = []; RES = dict(criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0])
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
    P("SHK2 grade (supply S1; SHK1's model + cooling). Units v_f = 1. kappa = 1/2 FITTED; not theory closed.")
    # ---------------- known answers
    ka = json.load(open(os.path.join(HERE, "shk2_fluid_ka.json")))
    kn, ks = ka["KA_N"]["pass_"], ka["KA_S"]["pass_"]
    kc = json.load(open(os.path.join(HERE, "shk2_kacool.json")))["pass_"]
    kk = json.load(open(os.path.join(HERE, "shk2_kth.json")))["KA_KTH"]
    # KA-COOL (b)
    a = cells_of("main", "canonical", (9.4,), ctag(1e6, 3)); b = cells_of("main", "canonical", (9.4,), "nocool")
    kb = all(not x.get("missing") for x in a + b) and all(
        abs(x[q] / y[q] - 1) <= 1e-6 for x, y in zip(a, b) for q in ("D_k", "f_held", "layout_dex", "T2_fp"))
    # KA-C1
    c1ok = True; c1max = 0.0
    for fo in FOOT:
        for c in cells_of("main", fo, MASSES, "nocool"):
            if c.get("missing"):
                c1ok = False; continue
            ref = SHK1["C"][f"main|{fo}|{c['logMb']}|k{c['k']}"]
            for q in ("S_kin", "D_k", "layout_dex", "f_held", "T2_fp"):
                d = abs(c[q] / ref[q] - 1); c1max = max(c1max, d); c1ok &= d <= 1e-9
    RES["KA"] = dict(KA_N=kn, KA_S=ks, KA_COOL_a=kc, KA_COOL_b=bool(kb), KA_KTH=kk, KA_C1=bool(c1ok), KA_C1_maxrel=c1max)
    P(f"KA-N {'PASS' if kn else 'FAIL'}; KA-S {'PASS' if ks else 'FAIL'} (max |r/r0-1| {ka['KA_S']['max_dev']:.1e}); KA-COOL (a) {'PASS' if kc else 'FAIL'}; "
      f"KA-COOL (b) continuity c_psi 1e6 vs no cooling {'PASS' if kb else 'FAIL'}; KA-KTH {'PASS' if kk else 'FAIL'}; "
      f"KA-C1 (SHK1 MAIN reproduced, max rel {c1max:.1e}) {'PASS' if c1ok else 'FAIL'}")
    lane_ka = kn and ks and kc and kb and kk and c1ok
    # ---------------- C1 (no cooling), MAIN grid, C0 grid
    RES["points"] = {}
    for fo in FOOT:
        P(f"\n=== {fo} ===")
        cs = cells_of("main", fo, MASSES, "nocool"); w = point_word(cs)
        RES["points"][f"C1|{fo}"] = dict(word=w, dwarf=point_word([c for c in cs if c.get("logMb") == 9.4]), cells=cs)
        P(f"  C1 (no cooling = SHK1 MAIN): {w}")
        for c in cs: P(fmt(c, fo, c.get("logMb")))
        mains = {}
        for (cp, n) in GRID:
            cs = cells_of("main", fo, MASSES, ctag(cp, n)); mains[(cp, n)] = cs
            w = point_word(cs); dw = point_word([c for c in cs if c.get("logMb") == 9.4])
            RES["points"][f"MAIN|{fo}|{cp:g}|{n}"] = dict(word=w, dwarf=dw, passes=sum(c.get("passes", 0) for c in cs), cells=cs)
            P(f"  MAIN c_psi {cp:g} v_f, n {n}: {w} (dwarf end {dw}); passes {sum(c.get('passes', 0) for c in cs)}/20")
            for c in cs: P(fmt(c, fo, c.get("logMb"), cp))
        for (cp, n) in GRID:
            cs = cells_of("base", fo, MASSES, ctag(cp, n))
            w = point_word(cs)
            RES["points"][f"C0|{fo}|{cp:g}|{n}"] = dict(word=w, cells=cs)
            P(f"  C0 (cooling, no switch) c_psi {cp:g}, n {n}: {w}")
            for c in cs: P(fmt(c, fo, c.get("logMb"), cp))
        bp = best_point(mains); bpd = best_point({p: [c for c in cs if c.get("logMb") == 9.4] for p, cs in mains.items()})
        RES["points"][f"best|{fo}"] = bp; RES["points"][f"best_dwarf|{fo}"] = bpd
        P(f"  best point (frozen rank): {bp}; dwarf-end best point: {bpd}")
    # ---------------- lane words
    RES["lane"] = {}
    for fo in FOOT:
        bp = RES["points"][f"best|{fo}"]; bpd = RES["points"][f"best_dwarf|{fo}"]
        onlaw = [p for p in GRID if RES["points"][f"MAIN|{fo}|{p[0]:g}|{p[1]}"]["word"] == "ON THE LAW"]
        onlaw_d = [p for p in GRID if RES["points"][f"MAIN|{fo}|{p[0]:g}|{p[1]}"]["dwarf"] == "ON THE LAW"]
        def resw(p, dwarf=False):
            cs = cells_of("main", fo, (9.4,) if dwarf else MASSES, ctag(*p), N=200)
            return point_word(cs)
        if not lane_ka:
            lw = "NOT EVALUABLE (lane known answer fails)"
        elif bp is None:
            lw = "NOT EVALUABLE (no cooled point evaluable)"
        elif onlaw:
            rob = [p for p in onlaw if resw(p) == "ON THE LAW"]
            lw = f"COOLING SUFFICES at {rob}" if rob else f"COOLING SUFFICES AT N_z 400 ONLY (NOT ROBUST) at {onlaw}"
        else:
            lw = RES["points"][f"MAIN|{fo}|{bp[0]:g}|{bp[1]}"]["word"] + f" (best point c_psi {bp[0]:g}, n {bp[1]})"
        if not lane_ka:
            dw = "NOT EVALUABLE"
        elif bpd is None:
            dw = "NOT EVALUABLE (no cooled point evaluable at 9.4)"
        elif onlaw_d:
            rob = [p for p in onlaw_d if resw(p, True) == "ON THE LAW"]
            dw = f"COOLING SUFFICES at {rob}" if rob else f"COOLING SUFFICES AT N_z 400 ONLY (NOT ROBUST) at {onlaw_d}"
        else:
            dw = RES["points"][f"MAIN|{fo}|{bpd[0]:g}|{bpd[1]}"]["dwarf"] + f" (best point c_psi {bpd[0]:g}, n {bpd[1]})"
        RES["lane"][fo] = dict(word=lw, dwarf=dw)
        P(f"LANE WORD [{fo}]: {lw}; dwarf end: {dw}")
    # ---------------- KA-RES at the best point(s)
    RES["RES"] = {}
    for fo in FOOT:
        bp = RES["points"][f"best|{fo}"]
        if bp is None:
            continue
        lo = cells_of("main", fo, MASSES, ctag(*bp), N=200); hi = RES["points"][f"MAIN|{fo}|{bp[0]:g}|{bp[1]}"]["cells"]
        if any(c.get("missing") for c in lo):
            P(f"KA-RES [{fo}] best point {bp}: N_z 200 runs missing"); continue
        ok = all(abs(l["D_k"] / h["D_k"] - 1) <= 0.10 and abs(l["f_held"] - h["f_held"]) <= 0.10 for l, h in zip(lo, hi) if l["k"] == 2)
        RES["RES"][fo] = dict(point=bp, pass_=bool(ok), word_N200=point_word(lo), cells_N200=lo)
        P(f"KA-RES [{fo}] best point {bp}: N_z 200 word {point_word(lo)}; " + "; ".join(
            f"{l['logMb']} k2 D_2 {l['D_k']:.3f} vs {h['D_k']:.3f}, f_held {l['f_held']:.3f} vs {h['f_held']:.3f}, layout {l['layout_dex']:.3f} vs {h['layout_dex']:.3f}, T2 {l['T2_fp']:.3f} vs {h['T2_fp']:.3f}"
            for l, h in zip(lo, hi) if l["k"] == 2) + f" -> {'PASS' if ok else 'FAIL'}")
    # ---------------- cluster-like 11.5
    P("\n=== cluster-like log M_b 11.5 (reported; same cell rules) ===")
    RES["c115"] = {}
    for fo in FOOT:
        P(f"  [{fo}] v_f = {vf_kms(fo, 11.5):.0f} km/s (9.4: {vf_kms(fo, 9.4):.0f}, 10.45: {vf_kms(fo, 10.45):.0f})")
        for lab, arm, pts in (("C1 no cooling", "main", [None]), ("MAIN", "main", GRID), ("C0 n=3", "base", [(c, 3) for c in (0.3, 1.0, 3.0, 10.0)])):
            for p in pts:
                tg = "nocool" if p is None else ctag(*p)
                cs = cells_of(arm, fo, (11.5,), tg)
                if any(c.get("missing") for c in cs):
                    P(f"    {lab} {p}: missing"); continue
                stands = all(c["evaluable"] and all(c[t] for t in TESTS) for c in cs)
                fails = sorted({t for c in cs for t in TESTS if not c[t]})
                wd = ("STANDS ON THE LAW" if stands else ("NOT EVALUABLE" if not all(c["evaluable"] for c in cs) else "DOES NOT STAND (fails " + ", ".join(fails) + ")"))
                RES["c115"][f"{lab}|{fo}|{p}"] = dict(word=wd, cells=cs)
                P(f"    {lab} {'' if p is None else f'c_psi {p[0]:g} n {p[1]}'}: {wd}" + ("" if p is None else f" (c_psi = {p[0] * vf_kms(fo, 11.5):.0f} km/s)"))
                for c in cs: P(fmt(c, fo, 11.5, None if p is None else p[0]))
    # ---------------- MUTATE
    P("\n=== MUTATE ===")
    RES["MUTATE"] = {}
    mz = c1ok and all(RES["points"][f"C1|{fo}"]["word"] != "ON THE LAW" for fo in FOOT)
    RES["MUTATE"]["MZ"] = bool(mz)
    P(f"MZ (cooling off = C1): SHK1 reproduced {c1ok}, C1 words {[RES['points'][f'C1|{fo}']['word'] for fo in FOOT]} -> {'BITES' if mz else 'DOES NOT BITE'}")
    pts = {(1.0, 3)} | {tuple(RES["points"][f"best|{fo}"]) for fo in FOOT if RES["points"][f"best|{fo}"]}
    for fo in FOOT:
        mu_all = []; mc_ch = []
        for p in sorted(pts):
            mu = cells_of("m1", fo, MASSES, ctag(*p))
            if not any(c.get("missing") for c in mu):
                mu_all += mu
                P(f"  MU [{fo}] {p}: event_rel " + ", ".join(f"{c['event_rel']:.1e}" for c in mu if c['k'] == 2) + f"; word {point_word(mu)}")
                for c in mu: P(fmt(c, fo, c['logMb'], p[0]))
            else:
                P(f"  MU [{fo}] {p}: missing")
            mc = cells_of("main", fo, MASSES, ctag(*p, mask="unswitched")); mm = RES["points"][f"MAIN|{fo}|{p[0]:g}|{p[1]}"]["cells"]
            if not any(c.get("missing") for c in mc):
                ch = [(c["logMb"], c["k"], t) for c, m in zip(mc, mm) for t in TESTS if (m.get(t) != c.get(t))]
                wch = point_word(mc) != point_word(mm)
                mc_ch.append((p, ch, wch))
                P(f"  MC [{fo}] {p}: word {point_word(mc)} vs MAIN {point_word(mm)}; outcome changes {ch}")
                for c in mc: P(fmt(c, fo, c['logMb'], p[0]))
            else:
                P(f"  MC [{fo}] {p}: missing")
        bmu = bool(mu_all) and all(c["event_rel"] > 1e-8 for c in mu_all if not c.get("missing"))
        bmc = any(ch or wch for _, ch, wch in mc_ch)
        RES["MUTATE"][f"MU|{fo}"] = bmu; RES["MUTATE"][f"MC|{fo}"] = bmc
        P(f"MU [{fo}] unpaid switch + cooling: KA-E (i) fails in every run -> {'BITES' if bmu else 'DOES NOT BITE'}")
        P(f"MC [{fo}] cooling only on unswitched charge -> {'BITES' if bmc else 'DOES NOT BITE'}")
    # ---------------- S2 reported
    P("\n=== S2 (reported only; SHK1's calibrated supply, KA-SUP(S2) fails) ===")
    for fo in FOOT:
        bp = RES["points"][f"best|{fo}"]
        if bp is None:
            continue
        cs = cells_of("main", fo, MASSES, ctag(*bp), rundir="runs_S2")
        if any(c.get("missing") for c in cs):
            P(f"  [{fo}] {bp}: missing"); continue
        P(f"  [{fo}] best point {bp}: {point_word(cs)}")
        for c in cs: P(fmt(c, fo, c['logMb'], bp[0]))
    P("Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.")
    def clean(o):
        if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)): return [clean(x) for x in o]
        if isinstance(o, (np.floating, float)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, np.bool_): return bool(o)
        return o
    json.dump(clean(RES), open(os.path.join(HERE, "shk2_grade.json"), "w"), indent=1)
    open(os.path.join(HERE, "shk2_grade.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

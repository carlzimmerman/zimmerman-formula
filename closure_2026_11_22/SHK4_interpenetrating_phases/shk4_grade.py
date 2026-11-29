#!/usr/bin/env python3
"""SHK4 grader (modified copy of SHK3's shk3_grade.py: geometry/part_C rebuilt for two shell sets; FROZEN_CRITERIA.md
sections 4-6).

    python3 -I -B shk4_grade.py        -> shk4_grade.out / .json

Units G = a0 = M_b = 1 (v_f = 1). Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import shk4_fluid as F                                                                  # noqa: E402

GAM = F.GAM; FOOT = ("canonical", "alt"); MASSES = (9.4, 10.45); KS = (2, 3)
SHK1_RUNS = os.path.join(HERE, "..", "SHK1_shock_heat_pays_switch", "fluid_runs_S1")
SHK3_RUNS = os.path.join(HERE, "..", "SHK3_heat_free_held_phase", "runs_S1")


def load(rundir, arm, fo, lM, N=400):
    tag = f"{arm}_{fo}_{lM:g}_N{N}"
    pz = os.path.join(rundir, tag + ".npz"); pj = os.path.join(rundir, tag + ".json")
    if not (os.path.exists(pz) and os.path.exists(pj)):
        return None
    return dict(np.load(pz, allow_pickle=True)), json.load(open(pj))


def grade_cell(z, j, k, arm):
    cell = j["cell"]; Rk = cell[f"x_k{k}"]; dem = cell[f"demand{k}"]
    r = z["r"]; dM = z["dM"]; Qc = float(z["Qc"]); e = z["e"]; v = z["v"]
    rh = z["rh"]; uh = z["uh"]; mh = z["mh"]
    rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl)
    Qtot = lambda R: F.enclosed_total(r, dM, Qc, rh, mh, R)
    Qhot = lambda R: F.enclosed(r, dM, Qc, R)
    QRk = float(Qtot(Rk)); QhRk = float(Qhot(Rk)); Dk = QRk / dem
    fheld = (QRk - QhRk) / QRk
    # held S_kin
    ins_h = rh <= Rk
    if ins_h.any():
        gh_ = (F.Mb(rh[ins_h]) + Qtot(rh[ins_h])) / rh[ins_h]**2
        Sk_h = float(math.sqrt(np.sum(mh[ins_h] * uh[ins_h]**2) / np.sum(mh[ins_h] * rh[ins_h] * gh_)))
    else:
        Sk_h = float("nan")
    # hot S_kin (SHK1's definition on hot zones)
    vz = 0.5 * (v + np.concatenate([[0.0], v[:-1]])); inside = rc <= Rk
    gz = (F.Mb(rc) + Qtot(rc)) / rc**2
    Sk_hot = float(math.sqrt(np.sum(dM[inside] * vz[inside]**2) / np.sum(dM[inside] * rc[inside] * gz[inside]))) if inside.any() else float("nan")
    Ds = z[f"D{k}s"]
    Dsd = float(np.std(Ds)) if Ds.size else float("nan"); Dmean = float(np.mean(Ds)) if Ds.size else float("nan")
    settled = bool(Sk_h == Sk_h and Sk_h <= 0.10 and Ds.size > 0 and Dsd <= 0.05 * Dmean)
    rr = np.geomspace(0.1 * Rk, Rk, 20)
    grun = (F.Mb(rr) + Qtot(rr)) / rr**2; gl = F.glaw(rr)
    layout = float(np.median(np.abs(np.log10(grun / gl))))
    # held static balance
    sel = (rh >= 0.1 * Rk) & (rh <= Rk)
    bal = float(np.median(np.abs(z["ph"][sel] + z["gh"][sel]) / np.abs(z["gh"][sel]))) if sel.any() else float("nan")
    # hot region
    hot = (GAM - 1) * e >= 0.05 * rc * gz
    Rhot = float(rc[hot].max()) if hot.any() else 0.0
    # held half-mass radius
    if mh.size:
        o = np.argsort(rh); cw = np.cumsum(mh[o]); rhalf = float(rh[o][np.searchsorted(cw, 0.5 * cw[-1])])
    else:
        rhalf = float("nan")
    # keyed but unswitched hot zones inside R_k: share and heat / exact cost
    keyed = z["keyed"].astype(bool); ku = keyed & inside & (np.arange(r.size) >= 1)
    ku_share = float(np.sum(dM[ku]) / QRk)
    ratio = float("nan")
    if ku.any() and arm != "ma":
        EW0 = F.EW_held(rh, mh); rs_ = []
        for i in np.where(ku)[0]:
            c_ = F.EW_held(np.concatenate([rh, [r[i - 1], r[i]]]), np.concatenate([mh, [0.5 * dM[i], 0.5 * dM[i]]])) - EW0
            rs_.append(dM[i] * e[i] / c_ if c_ > 0 else float("inf"))
        ratio = float(np.median(rs_))
    hot_e_med = float(np.median(e[inside])) if inside.any() else float("nan")
    c = dict(k=k, R_k=Rk, status=j["status"], steps=j["steps"], t_over_t0=j["t"] / j["t0"], clip_frac=j["clip_frac"], reflect=j["reflect"],
             S_kin_held=Sk_h, S_kin_hot=Sk_hot, D_k=Dk, D_last_sd_over_mean=Dsd / Dmean if Dmean == Dmean and Dmean else float("nan"),
             settled=settled, in_band=bool(0.794 <= Dk <= 1.26), layout_dex=layout, layout_ok=bool(layout <= 0.054),
             f_held=fheld, f_held_ok=bool(fheld >= 0.794), hot_share=1 - fheld, hot_over_Qlaw=QhRk / float(F.Qlaw(Rk)),
             held_over_Qlaw=(QRk - QhRk) / float(F.Qlaw(Rk)), held_balance=bal, R_hot_over_Rk=Rhot / Rk, R_hot_over_Rta=Rhot / cell["x_ta"],
             held_half_mass_r=rhalf, held_half_mass_r_over_Rk=rhalf / Rk, keyed_unswitched_share=ku_share, keyed_unswitched_heat_over_cost=ratio,
             hot_e_median_inside=hot_e_med, W_switch=j["W_switch"], n_events=j["n_events"], remesh_over_Wsw=j["remesh_over_Wsw"], U_res=j["U_res"],
             event_rel=j["event_rel"], drift_rel=j["drift_rel"], ledger_rel=j["ledger_rel"], t_first_over_t0=j["t_first_switch"] / j["t0"],
             held_charge=j["held_charge"], n_hot_zones=j["n_hot_zones"])
    c["evaluable"] = bool(j["status"] == "done" and j["clip_frac"] <= 0.01)
    return c


def word(cells, dwarf=False):
    if not cells or not all(c["evaluable"] for c in cells):       # a missing cell is not evaluable
        return "NOT EVALUABLE"
    if not all(c["settled"] for c in cells):
        return "DOES NOT SETTLE"
    if sum(c["f_held"] < 0.794 for c in cells) >= (1 if dwarf else 2):
        if all(c["in_band"] and c["layout_ok"] for c in cells):
            return "HELD ON THE LAW BUT HOT HALO REMAINS"
        return "HOT HALO REMAINS, OFF THE LAYOUT"
    if not all(c["in_band"] and c["layout_ok"] and c["f_held_ok"] for c in cells):
        return "OFF THE LAYOUT"
    return "LANDS ON THE LAW"


def outcome(c):
    return tuple(bool(c[x]) for x in ("settled", "in_band", "layout_ok", "f_held_ok"))


def maxrel(za, zb, keys):
    mx = 0.0
    for key in keys:
        a_ = np.asarray(za[key], float); b_ = np.asarray(zb[key], float)
        if a_.shape != b_.shape:
            return float("inf")
        if np.any(a_) or np.any(b_):
            mx = max(mx, float(np.max(np.abs(a_ - b_) / np.maximum(np.abs(b_), 1e-300))))
    return mx


def main():
    OUT = []; RES = dict(criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0])
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
    P("SHK4 grade (interpenetrating held and hot phases). Units v_f = 1, energies M_b v_f^2. kappa = 1/2 FITTED; not theory closed.")
    ka = json.load(open(os.path.join(HERE, "shk4_fluid_ka.json")))
    kaN, kaS, kaG = ka["KA_N"]["pass_"], ka["KA_S"]["pass_S"], ka["KA_S"]["pass_Gi"] and ka["KA_G"]["pass_"]
    P(f"KA-N {'PASS' if kaN else 'FAIL'}; KA-S max|r/r0-1| {ka['KA_S']['max_dev']:.2e} -> {'PASS' if kaS else 'FAIL'}; "
      f"KA-G (i) {ka['KA_S']['median_dlog_g_vs_law']:.1e} dex, (ii) median |dr/r| {ka['KA_G']['median_rel_r']:.1e}, Q12/law {ka['KA_G']['Q12_node_over_law']:.5f} -> {'PASS' if kaG else 'FAIL'}")
    # KA-B
    mx = 0.0; n = 0
    for fo in FOOT:
        for lM in MASSES:
            a_ = os.path.join(HERE, "runs_S1", f"base_{fo}_{lM:g}_N400.npz"); b_ = os.path.join(SHK1_RUNS, f"base_{fo}_{lM:g}_N400.npz")
            if not (os.path.exists(a_) and os.path.exists(b_)):
                mx = float("inf"); continue
            mx = max(mx, maxrel(np.load(a_), np.load(b_), ("r", "v", "e"))); n += 1
    kaB = bool(mx <= 1e-12 and n == 4); RES["KA_B"] = dict(max_rel=mx, n=n, pass_=kaB)
    P(f"KA-B (BASE vs SHK1 base, {n} runs, r v e): max rel diff {mx:.3e} -> {'PASS' if kaB else 'FAIL'}")
    # KA-CTRL
    mxc = 0.0; mxs = 0.0; nc = 0; same_stop = True
    for fo in FOOT:
        for lM in MASSES:
            L = load(os.path.join(HERE, "runs_ctrl"), "main", fo, lM); R3 = load(SHK3_RUNS, "main", fo, lM)
            if L and R3:
                nc += 1; mxc = max(mxc, maxrel(L[0], R3[0], ("r", "v", "e", "H")))
                same_stop &= (L[1]["status"] == R3[1]["status"] and L[1]["steps"] == R3[1]["steps"])
            else:
                mxc = float("inf")
            L = load(os.path.join(HERE, "runs_ctrl"), "c1", fo, lM); b_ = os.path.join(SHK1_RUNS, f"main_{fo}_{lM:g}_N400.npz")
            if L and os.path.exists(b_):
                nc += 1; mxs = max(mxs, maxrel(L[0], np.load(b_), ("r", "v", "e", "H")))
            else:
                mxs = float("inf")
    kaC = bool(mxc == 0.0 and same_stop and mxs <= 1e-12 and nc == 8)
    RES["KA_CTRL"] = dict(contact_max_rel=mxc, contact_same_stop=same_stop, shk1_max_rel=mxs, n=nc, pass_=kaC)
    P(f"KA-CTRL: C-contact vs SHK3 MAIN (4 runs): max rel diff {mxc:.1e}, same stop/step {same_stop}; C-SHK1 vs SHK1 MAIN (4 runs): {mxs:.1e} -> {'PASS' if kaC else 'FAIL'}")
    for fo in FOOT:
        for lM in MASSES:
            L = load(os.path.join(HERE, "runs_ctrl"), "main", fo, lM)
            if L:
                P(f"   C-contact {fo} {lM}: {L[1]['status']} at t/t0 {L[1]['t'] / L[1]['t0']:.3f}, {L[1]['n_held']} zones switched")
    # KA-RES
    lo = load(os.path.join(HERE, "runs_S1"), "base", "canonical", 10.45, 200); hi = load(os.path.join(HERE, "runs_S1"), "base", "canonical", 10.45, 400)
    kaR = False
    if lo and hi:
        def med_e(z, Rk):
            r = z["r"]; rc = 0.5 * (r + np.concatenate([[0.0], r[:-1]])); m = rc <= Rk; e = z["e"][m]; w_ = z["dM"][m]
            o = np.argsort(e); cw = np.cumsum(w_[o]) / np.sum(w_); return float(e[o][np.searchsorted(cw, 0.5)])
        cl = grade_cell(lo[0], lo[1], 2, "base"); ch = grade_cell(hi[0], hi[1], 2, "base")
        el = med_e(lo[0], cl["R_k"]); eh = med_e(hi[0], ch["R_k"])
        kaR = bool(abs(cl["D_k"] / ch["D_k"] - 1) <= 0.10 and abs(el / eh - 1) <= 0.10)
        RES["KA_RES"] = dict(D2_N200=cl["D_k"], D2_N400=ch["D_k"], e_N200=el, e_N400=eh, pass_=kaR)
        P(f"KA-RES base canonical 10.45: D_2 {cl['D_k']:.4f} / {ch['D_k']:.4f}; median e in R_2 {el:.4f} / {eh:.4f} -> {'PASS' if kaR else 'FAIL'}")
    P("KA-SUP: known limitation (S1 = CLA2's smooth control, dust D_2 0.35 / 0.68), reported, NOT gated.")
    RES["C"] = {}; words = {}

    def do(sup, arm, fo, masses, N=400):
        cells = []
        for lM in masses:
            L = load(os.path.join(HERE, f"runs_{sup}"), arm, fo, lM, N)
            if L is None:
                P(f"  [{sup} {arm} {fo} {lM} N{N}] MISSING"); continue
            z, j = L
            for k in KS:
                c = grade_cell(z, j, k, arm); c["logMb"] = lM; cells.append(c); RES["C"][f"{sup}|{arm}|{fo}|{lM}|N{N}|k{k}"] = c
                P(f"  [{sup} {arm} {fo} {lM} N{N} k{k}] {c['status']} t/t0 {c['t_over_t0']:.3f} ({c['steps']} steps) | S_kin held {c['S_kin_held']:.3f} hot {c['S_kin_hot']:.3f} "
                  f"settled {c['settled']} (D sd/mean {c['D_last_sd_over_mean']:.3f}) | D_k {c['D_k']:.3f} | layout {c['layout_dex']:.3f} | f_held {c['f_held']:.3f} "
                  f"| hot share {c['hot_share']:.3f} (hot/Q_law {c['hot_over_Qlaw']:.3f}, held/Q_law {c['held_over_Qlaw']:.3f}) | held balance {c['held_balance']:.3f} "
                  f"| r_half,held/R_k {c['held_half_mass_r_over_Rk']:.2f} | R_hot/R_k {c['R_hot_over_Rk']:.2f} R_hot/R_ta {c['R_hot_over_Rta']:.2f} "
                  f"| keyed-unswitched {c['keyed_unswitched_share']:.3f} (heat/cost {c['keyed_unswitched_heat_over_cost']:.2f}) | hot e med {c['hot_e_median_inside']:.3f} "
                  f"| events {c['n_events']} W_sw {c['W_switch']:.2f} first t/t0 {c['t_first_over_t0']:.3f} remesh/W {c['remesh_over_Wsw']:.1e} U_res {c['U_res']:.1e} "
                  f"| event {c['event_rel']:.1e} drift {c['drift_rel']:.1e} ledger {c['ledger_rel']:.1e} | clip {c['clip_frac']:.1e} reflect {c['reflect']}")
        return cells

    for sup, arms in (("S1", ("main", "base", "mu", "mp", "ma")), ("S2", ("main", "base"))):
        for arm in arms:
            for fo in FOOT:
                cells = do(sup, arm, fo, MASSES)
                if not cells:
                    continue
                wd = word(cells); dw = word([c for c in cells if c["logMb"] == 9.4], dwarf=True)
                kae = all(c["event_rel"] <= 1e-8 and c["drift_rel"] <= 0.02 and c["ledger_rel"] <= 1e-10 for c in cells)
                words[f"{sup}|{arm}|{fo}"] = dict(word=wd, dwarf=dw, KA_E=kae)
                P(f"WORD [{sup} {arm} {fo}]: {wd}; dwarf end: {dw}; KA-E {'PASS' if kae else 'FAIL'}")
    for fo in FOOT:
        cells = do("S1", "main", fo, MASSES, 200)
        if cells:
            words[f"S1|main|{fo}|N200"] = dict(word=word(cells), dwarf=word([c for c in cells if c["logMb"] == 9.4], dwarf=True))
            P(f"WORD [S1 main {fo} N_z 200]: {words[f'S1|main|{fo}|N200']['word']}")
    for fo in FOOT:
        for N in (400, 200):
            cells = do("S1", "main", fo, (11.5,), N)
            if cells:
                words[f"S1|main|{fo}|11.5|N{N}"] = word(cells); P(f"CLUSTER CELL 11.5 [main {fo} N_z {N}]: {words[f'S1|main|{fo}|11.5|N{N}']}")
    RES["lane"] = {}
    for fo in FOOT:
        wm = words.get(f"S1|main|{fo}", {})
        ka_ok = kaN and kaS and kaG and kaB and kaC and kaR and wm.get("KA_E", False)
        lw = wm.get("word", "NOT EVALUABLE") if ka_ok else "NOT EVALUABLE"
        dw = wm.get("dwarf", "NOT EVALUABLE") if ka_ok else "NOT EVALUABLE"
        w2 = words.get(f"S1|main|{fo}|N200", {}).get("word")
        if w2 is not None and w2 != wm.get("word"):
            lw += " (NOT RESOLUTION-STABLE)"
        RES["lane"][fo] = dict(word=lw, dwarf=dw, word_unGated=wm.get("word"), N200=w2, known_answers_ok=ka_ok)
        P(f"LANE WORD [{fo}]: {lw}; dwarf end: {dw}; (computed word before gates {wm.get('word')}; N_z 200 word {w2}; known answers {'all PASS' if ka_ok else 'some FAIL'})")
    # MUTATE
    for fo in FOOT:
        m = [RES["C"].get(f"S1|main|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        u = [RES["C"].get(f"S1|mu|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        pp = [RES["C"].get(f"S1|mp|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        aa = [RES["C"].get(f"S1|ma|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        if all(u):
            b = all(x["event_rel"] > 1e-8 for x in u); RES[f"MU|{fo}"] = b
            P(f"MUTATE MU [{fo}] unpaid: KA-E (i) fails in every run: {b} -> {'BITES' if b else 'DOES NOT BITE'}")
        if all(pp) and all(m):
            ch = [(x["logMb"], x["k"]) for x, y in zip(m, pp) if outcome(x) != outcome(y)]
            b = bool(ch) or words[f"S1|mp|{fo}"]["word"] != words[f"S1|main|{fo}"]["word"]
            RES[f"MP|{fo}"] = dict(bites=b, outcome_changes=ch)
            P(f"MUTATE MP [{fo}] held shells feel hot pressure: outcome changes {ch}; word {words[f'S1|mp|{fo}']['word']} vs MAIN {words[f'S1|main|{fo}']['word']} -> {'BITES' if b else 'DOES NOT BITE'}")
        if all(aa) and all(m):
            fell = [(x["held_half_mass_r"] < 0.7 * y["held_half_mass_r"]) or (x["S_kin_held"] > 0.10) for x, y in zip(aa, m)]
            b = all(fell); RES[f"MA|{fo}"] = dict(bites=b, per_cell=fell,
                                                    r_half_ratio=[x["held_half_mass_r"] / y["held_half_mass_r"] for x, y in zip(aa, m)])
            P(f"MUTATE MA [{fo}] push off: held falls in every cell {b} (r_half ratio " + ", ".join(f"{x['held_half_mass_r'] / y['held_half_mass_r']:.2f}" for x, y in zip(aa, m))
              + f"; S_kin held " + ", ".join(f"{x['S_kin_held']:.2f}" for x in aa) + f") -> {'BITES' if b else 'DOES NOT BITE'}")
    RES["words"] = words
    P("Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, "shk4_grade.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "shk4_grade.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""SHK3 grader (copy of SHK1's shk1_grade.py: Law, load, geometry and part_C kept; Part B removed; contact share,
checkerboard, ledger, KA-C1, resolution, cluster cell and MUTATE added; FROZEN_CRITERIA.md sections 4-6).

    python3 -I -B shk3_grade.py        -> shk3_grade.out / .json

Units G = a0 = M_b = 1 (v_f = 1). Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import shk3_fluid as F                                                                  # noqa: E402

GAM = F.GAM; FOOT = ("canonical", "alt"); MASSES = (9.4, 10.45); KS = (2, 3)
NS = np.arange(1, 400)


def series_tail(R, x):                       # Int_R^inf w'(S/r^2) dr = R sum x^n/(2n-1), x = S/R^2 = R sqrt(x) atanh(sqrt(x))/... exact series
    x = min(x, F.SCLIP); return float(R * np.sum(x ** NS / (2 * NS - 1)))


class Law:
    """the law's held profile for the Plummer baryons, on a fine grid."""
    def __init__(self, Rk):
        self.Rk = Rk
        self.r = np.geomspace(1e-3, 50 * Rk, 20000)
        self.Q = F.Qlaw(self.r); self.s = self.Q / self.r**2; self.A = self.s / (1 - self.s)
        # cumulative Int_r^{Rk} A dr' (DSW1's psi_A) on the grid (0 beyond Rk)
        lr = np.log(self.r); f = self.A * self.r
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lr))])     # Int_{r0}^{r} A dr
        IRk = float(np.interp(math.log(Rk), lr, cum))
        self.psiA = np.where(self.r <= Rk, IRk - cum, 0.0)
        self.Qk = float(F.Qlaw(Rk)); self.tail = series_tail(Rk, self.Qk / Rk**2)
        self.psiA_inf = self.psiA + self.tail                                                  # + held field beyond R_k
        x = np.minimum(self.s, F.SCLIP); sq = np.sqrt(x)
        self.c_io = self.r * sq * np.arctanh(sq)                                              # inside-out: Int_r^inf w'(Q(r)/r'^2) dr'
        # E_W of the law's held profile inside R_k (no tail) and with the tail
        m = self.r <= Rk; rr = self.r[m]; ww = F.w(self.s[m])
        self.EW_in = float(np.trapz(rr**2 * ww, rr))
        nn = np.arange(2, 400); xk = self.Qk / Rk**2
        self.EW_tail = float(Rk**3 * np.sum(xk ** nn / (nn * (2 * nn - 3))))

    def r_of_Q(self, Q): return np.interp(Q, self.Q, self.r)
    def at(self, arr, r): return np.interp(r, self.r, arr)


def load(rundir, arm, fo, lM, N=400):
    tag = f"{arm}_{fo}_{lM:g}_N{N}"
    pz = os.path.join(rundir, tag + ".npz"); pj = os.path.join(rundir, tag + ".json")
    if not (os.path.exists(pz) and os.path.exists(pj)):
        return None
    z = dict(np.load(pz, allow_pickle=True)); j = json.load(open(pj))
    return z, j


def geometry(z):
    r = z["r"]; rl = np.concatenate([[0.0], r[:-1]]); rc = 0.5 * (r + rl); dM = z["dM"]; Qc = float(z["Qc"])
    cum = np.cumsum(dM)
    Qmid = cum - 0.5 * dM                                   # charge to each zone's mid-mass (zone 0 from r = 0)
    Qrc = np.interp(rc, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum]))
    gz = (F.Mb(rc) + Qrc) / rc**2
    return r, rc, dM, Qc, cum, Qmid, gz


def part_C(z, j, cell, k):
    Rk = cell[f"x_k{k}"]; dem = cell[f"demand{k}"]
    r, rc, dM, Qc, cum, Qmid, gz = geometry(z)
    e = z["e"]; v = z["v"]; H = z["H"]
    vz = 0.5 * (v + np.concatenate([[0.0], v[:-1]]))
    inside = rc <= Rk
    Skin = float(math.sqrt(np.sum(dM[inside] * vz[inside]**2) / np.sum(dM[inside] * rc[inside] * gz[inside])))
    Ds = z[f"D{k}s"]
    Dsd = float(np.std(Ds)) if Ds.size else float("nan"); Dmean = float(np.mean(Ds)) if Ds.size else float("nan")
    Dk = float(np.interp(Rk, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum]))) / dem
    settled = bool(Skin <= 0.10 and Ds.size > 0 and Dsd <= 0.05 * Dmean)
    rr = np.geomspace(0.1 * Rk, Rk, 20)
    Qr = np.interp(rr, np.concatenate([[0.0], r]), np.concatenate([[Qc], cum]))
    grun = (F.Mb(rr) + Qr) / rr**2; gl = F.glaw(rr)
    layout = float(np.median(np.abs(np.log10(grun / gl))))
    fheld = float(np.sum(H[inside] * dM[inside]) / (Qc + np.sum(dM[inside])))
    hsel = (H > 0.5) & (rc >= 0.1 * Rk) & (rc <= Rk)
    fp = float(np.median(np.abs(z["apres"][hsel]) / np.abs(z["gnode"][hsel]))) if hsel.any() else float("nan")
    hot = (GAM - 1) * e >= 0.05 * rc * gz
    Rhot = float(rc[hot].max()) if hot.any() else 0.0
    heldq = float(np.sum(H * dM))
    eres = float(np.sum(H * dM * e) / heldq) if heldq > 0 else float("nan")
    t_sw = z["t_switch"]; r_sw = z["r_switch"]; ok = np.isfinite(t_sw)
    if ok.sum() > 3:
        ra = np.argsort(np.argsort(t_sw[ok])); rb = np.argsort(np.argsort(Qmid[ok]))
        spear = float(np.corrcoef(ra, rb)[0, 1])
    else:
        spear = float("nan")
    c = dict(k=k, R_k=Rk, status=j["status"], clip_frac=j["clip_frac"], S_kin=Skin, D_k=Dk, D_last_mean=Dmean, D_last_sd=Dsd,
             settled=settled, in_band=bool(0.794 <= Dk <= 1.26), layout_dex=layout, layout_ok=bool(layout <= 0.054),
             f_held=fheld, f_held_ok=bool(fheld >= 0.794), T2_fp=fp, T2_ok=bool(fp == fp and fp <= 0.132),
             R_hot=Rhot, R_hot_over_Rta=Rhot / cell["x_ta"], R_hot_over_Rk=Rhot / Rk,
             W_switch=j["W_switch"], U_end=j["U"], held_charge=heldq, residual_e_per_held=eres,
             residual_sigma2_over_half=(GAM - 1) * eres / 0.5 if eres == eres else float("nan"),
             event_rel=j["event_rel"], drift_rel=j["drift_rel"], n_events=j["n_events"], switch_order_spearman_t_vs_Q=spear,
             charge_inside_Rk=Dk * dem)
    c["evaluable"] = bool(j["status"] == "done" and j["clip_frac"] <= 0.01)
    return c


def lane_word(cells):
    if not all(c["evaluable"] for c in cells):
        return "NOT EVALUABLE"
    if not all(c["settled"] for c in cells):
        return "DOES NOT SETTLE"
    if sum(c["f_held"] < 0.5 for c in cells) >= len(cells) / 2:          # >= 2 of 4 cells (>= 1 of the 2 dwarf cells)
        return "HEAT SHORT"
    if not all(c["in_band"] and c["layout_ok"] and c["f_held_ok"] and c["T2_ok"] for c in cells):
        return "SETTLES OFF THE LAYOUT"
    return "HEAT PAYS AND SETTLES ON THE LAW"


SHK1_RUNS = os.path.join(HERE, "..", "SHK1_shock_heat_pays_switch", "fluid_runs_S1")
HF = ("main", "mu", "md")


def extra(z, j, cell, k, arm):
    """SHK3 additions to SHK1's part_C: contact share (graded T2 for heat-free arms), checkerboard, held heat, keyed."""
    Rk = cell[f"x_k{k}"]
    r, rc, dM, Qc, cum, Qmid, gz = geometry(z)
    e = z["e"]; v = z["v"]; H = z["H"] > 0.5; N = r.size
    rl = np.concatenate([[0.0], r[:-1]]); V = (4 * math.pi / 3) * (r**3 - rl**3); rho = dM / V
    pth = np.where(H, 0.0, (GAM - 1) * rho * e)                            # hot neighbours' thermal pressure only
    vl = np.concatenate([[0.0], v[:-1]]); dv = v - vl
    cs = np.sqrt(GAM * (GAM - 1) * np.maximum(e, 0.0))
    comp = (r * r * v - rl * rl * vl) < 0.0
    q = np.where(comp, rho * (F.CQ * dv * dv + F.CL * cs * np.abs(dv)), 0.0)
    pq = np.where(H, 0.0, pth + q)
    def share(Pn):
        Pin = np.concatenate([[0.0], Pn[:-1]]); Pout = np.concatenate([Pn[1:], [0.0]])
        ac = 4 * math.pi * rc**2 * (Pin - Pout) / dM
        sel = H & (rc >= 0.1 * Rk) & (rc <= Rk)
        return (float(np.median(np.abs(ac[sel]) / gz[sel])) if sel.any() else float("nan")), int(sel.sum())
    cth, nsel = share(pth); cq, _ = share(pq)
    ins = rc <= Rk
    pairs = ins[:-1] & ins[1:]
    alt = float(np.mean(H[:-1][pairs] != H[1:][pairs])) if pairs.any() else float("nan")
    heldq = float(np.sum(dM[H]))
    heldheat = float(np.sum(dM[H] * e[H]) / heldq) if heldq > 0 else float("nan")
    # own thermal pressure share of held weight (md, c1): SHK1-style per-zone gradient of the zone's own pressure
    keyed = z["keyed"].astype(bool); ku = keyed & ~H & ins
    ku_share = float(np.sum(dM[ku]) / (Qc + np.sum(dM[ins])))
    ratio_med = float("nan")
    if ku.any():
        dmh = F.held_masses(H.astype(float), dM); EW0 = F.E_W(r, dmh); rr = []
        for i in np.where(ku)[0]:
            Hn = H.astype(float).copy(); Hn[i] = 1.0
            c_ = F.E_W(r, F.held_masses(Hn, dM)) - EW0
            rr.append(dM[i] * e[i] / c_ if c_ > 0 else float("inf"))
        ratio_med = float(np.median(rr))
    # contiguous held blocks: held zones inside R_k without an unheld neighbour
    nb_un = np.zeros(N, bool); nb_un[1:] |= ~H[:-1]; nb_un[:-1] |= ~H[1:]
    sel = H & ins
    blk = float(np.mean(~nb_un[sel])) if sel.any() else float("nan")
    # mean held-zone density contrast against unheld zones inside R_k (sheet squeezing)
    sh = float(np.median(rho[H & ins]) / np.median(rho[~H & ins])) if (H & ins).any() and (~H & ins).any() else float("nan")
    return dict(contact_share=cth, contact_share_with_q=cq, n_held_graded=nsel, alternation=alt, checkerboard=bool(alt >= 0.5),
                held_heat_per_held=heldheat, keyed_unswitched_share=ku_share, keyed_unswitched_heat_over_cost_median=ratio_med,
                held_without_unheld_neighbour=blk, held_over_unheld_density_median=sh)


def grade_cell(z, j, k, arm, lM):
    c = part_C(z, j, j["cell"], k); c["logMb"] = lM
    c.update(extra(z, j, j["cell"], k, arm))
    c["T2_SHK1_node"] = c["T2_fp"]
    if arm in ("main", "mu"):
        c["T2_graded"] = c["contact_share"]
    else:                                   # c1, base, md: held zones may carry heat -> SHK1's measure (md: report both)
        c["T2_graded"] = c["T2_fp"]
    c["T2_ok"] = bool(c["T2_graded"] == c["T2_graded"] and c["T2_graded"] <= 0.132)
    led = j.get("ledger", {})
    c["ledger"] = led; c["steps"] = j["steps"]; c["status"] = j["status"]
    c["evaluable"] = bool(j["status"] == "done" and j["clip_frac"] <= 0.01)
    return c


def word(cells, dwarf=False):
    if not all(c["evaluable"] for c in cells):
        return "NOT EVALUABLE"
    if not all(c["settled"] for c in cells):
        return "DOES NOT SETTLE"
    if sum(c["f_held"] < 0.794 for c in cells) >= (1 if dwarf else 2):
        return "HALF SWITCH PERSISTS"
    if not all(c["in_band"] and c["layout_ok"] and c["f_held_ok"] and c["T2_ok"] for c in cells):
        return "SWITCHES BUT OFF THE LAYOUT"
    return "LANDS ON THE LAW"


def outcome(c):
    return tuple(bool(c[x]) for x in ("settled", "in_band", "layout_ok", "f_held_ok", "T2_ok"))


def main():
    OUT = []; RES = dict(criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0])
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
    P("SHK3 grade (heat-free held phase). Units v_f = 1, energies M_b v_f^2. kappa = 1/2 FITTED; not theory closed.")
    ka = json.load(open(os.path.join(HERE, "shk3_fluid_ka.json")))
    kaN, kaS = ka["KA_N"]["pass_"], ka["KA_S"]["pass_"]
    P(f"KA-N {'PASS' if kaN else 'FAIL'}; KA-S (MAIN held rules) max|r/r0-1| {ka['KA_S']['max_dev']:.2e} -> {'PASS' if kaS else 'FAIL'}")
    # KA-C1
    mx = 0.0; nfound = 0
    for arm_me, arm_1 in (("c1", "main"), ("base", "base")):
        for fo in FOOT:
            for lM in MASSES:
                a_ = os.path.join(HERE, "runs_S1", f"{arm_me}_{fo}_{lM:g}_N400.npz"); b_ = os.path.join(SHK1_RUNS, f"{arm_1}_{fo}_{lM:g}_N400.npz")
                if not (os.path.exists(a_) and os.path.exists(b_)):
                    mx = float("inf"); continue
                za = np.load(a_); zb = np.load(b_); nfound += 1
                for key in ("r", "v", "e", "H"):
                    d = np.max(np.abs(za[key] - zb[key]) / np.maximum(np.abs(zb[key]), 1e-300)) if np.any(zb[key]) or np.any(za[key]) else 0.0
                    mx = max(mx, float(d))
    kaC1 = bool(mx <= 1e-12)
    RES["KA_C1"] = dict(max_rel_diff=mx, n=nfound, pass_=kaC1)
    P(f"KA-C1 (C1 and BASE vs SHK1 fluid_runs_S1, {nfound} runs, r v e H): max rel diff {mx:.3e} -> {'PASS' if kaC1 else 'FAIL'}")
    # KA-RES
    lo = load(os.path.join(HERE, "runs_S1"), "base", "canonical", 10.45, 200); hi = load(os.path.join(HERE, "runs_S1"), "base", "canonical", 10.45, 400)
    kaR = False
    if lo and hi:
        cl = part_C(lo[0], lo[1], lo[1]["cell"], 2); ch = part_C(hi[0], hi[1], hi[1]["cell"], 2)
        def med_e_in(z, Rk):
            r, rc, dM, Qc, cum, Qmid, gz = geometry(z); m = rc <= Rk; e = z["e"][m]; w_ = dM[m]
            o = np.argsort(e); cw = np.cumsum(w_[o]) / np.sum(w_); return float(e[o][np.searchsorted(cw, 0.5)])
        el = med_e_in(lo[0], cl["R_k"]); eh = med_e_in(hi[0], ch["R_k"])
        kaR = bool(abs(cl["D_k"] / ch["D_k"] - 1) <= 0.10 and abs(el / eh - 1) <= 0.10)
        RES["KA_RES"] = dict(D2_N200=cl["D_k"], D2_N400=ch["D_k"], e_N200=el, e_N400=eh, pass_=kaR)
        P(f"KA-RES base 10.45 canonical: D_2 {cl['D_k']:.4f} (N 200) vs {ch['D_k']:.4f} (N 400); median e in R_2 {el:.4f} vs {eh:.4f} -> {'PASS' if kaR else 'FAIL'}")
    P("KA-SUP: known limitation (SHK1: S1 = CLA2's smooth control, dust D_2 0.35 / 0.68), reported, NOT gated.")
    RES["C"] = {}; words = {}
    def do(sup, arm, fo, masses, N=400, label=None):
        cells = []
        for lM in masses:
            L = load(os.path.join(HERE, f"runs_{sup}"), arm, fo, lM, N)
            if L is None:
                P(f"  [{sup} {arm} {fo} {lM} N{N}] MISSING"); continue
            z, j = L
            for k in KS:
                c = grade_cell(z, j, k, arm, lM); cells.append(c); RES["C"][f"{sup}|{arm}|{fo}|{lM}|N{N}|k{k}"] = c
                led = c["ledger"]
                P(f"  [{sup} {arm} {fo} {lM} N{N} k{k}] {c['status']} ({c['steps']} steps): S_kin {c['S_kin']:.3f} settled {c['settled']} | D_k {c['D_k']:.3f} "
                  f"| layout {c['layout_dex']:.3f} | f_held {c['f_held']:.3f} | T2 graded {c['T2_graded']:.3f} (contact {c['contact_share']:.3f}, +q {c['contact_share_with_q']:.3f}, "
                  f"SHK1 node {c['T2_SHK1_node']:.3f}) | checkerboard A {c['alternation']:.2f} {c['checkerboard']} | held heat {c['held_heat_per_held']:.3g} "
                  f"| keyed-unswitched {c['keyed_unswitched_share']:.3f} (heat/cost {c['keyed_unswitched_heat_over_cost_median']:.2f}) | rho_held/rho_hot {c['held_over_unheld_density_median']:.3g} "
                  f"| R_hot/R_k {c['R_hot_over_Rk']:.2f} R_hot/R_ta {c['R_hot_over_Rta']:.2f} | W_sw {c['W_switch']:.2f} U {c['U_end']:.2f} | event {c['event_rel']:.1e} drift {c['drift_rel']:.1e} "
                  f"| moved H1 {led.get('moved_H1', 0):.3g} H2 {led.get('moved_H2', 0):.3g} res {led.get('U_res', 0):.3g} nonadj {led.get('nonadjacent', 0):.3g} ledger {led.get('ledger_rel', 0):.1e} "
                  f"max held e {led.get('max_held_e', 0):.3g} | clip {c['clip_frac']:.1e}")
        return cells
    for sup in ("S1", "S2"):
        for arm in ("main", "base", "c1", "mu", "md"):
            if sup == "S2" and arm in ("mu", "md"):
                continue
            for fo in FOOT:
                cells = do(sup, arm, fo, MASSES)
                if not cells:
                    continue
                wd = word(cells); dw = word([c for c in cells if c["logMb"] == 9.4], dwarf=True)
                kae = all(c["event_rel"] <= 1e-8 and c["drift_rel"] <= 0.02 for c in cells)
                kae3 = all(c["ledger"].get("ledger_rel", 0) <= 1e-10 for c in cells)
                kae4 = all(c["ledger"].get("max_held_e", 0) == 0.0 for c in cells)
                words[f"{sup}|{arm}|{fo}"] = dict(word=wd, dwarf=dw, KA_E_i_ii=kae, KA_E_iii=kae3, KA_E_iv=kae4)
                P(f"WORD [{sup} {arm} {fo}]: {wd}; dwarf end: {dw}; KA-E (i,ii) {'PASS' if kae else 'FAIL'}, (iii) ledger {'PASS' if kae3 else 'FAIL'}, (iv) held cold {'PASS' if kae4 else 'FAIL'}")
    # resolution: MAIN N 200, every cell
    for fo in FOOT:
        cells = do("S1", "main", fo, MASSES, 200)
        if cells:
            wd = word(cells); words[f"S1|main|{fo}|N200"] = dict(word=wd, dwarf=word([c for c in cells if c["logMb"] == 9.4], dwarf=True))
            P(f"WORD [S1 main {fo} N_z 200]: {wd}")
    # cluster cell 11.5
    for fo in FOOT:
        for arm in ("main", "c1", "base"):
            cells = do("S1", arm, fo, (11.5,))
            if cells:
                words[f"S1|{arm}|{fo}|11.5"] = word(cells); P(f"CLUSTER CELL 11.5 [{arm} {fo}]: {words[f'S1|{arm}|{fo}|11.5']}")
        cells = do("S1", "main", fo, (11.5,), 200)
        if cells:
            words[f"S1|main|{fo}|11.5|N200"] = word(cells); P(f"CLUSTER CELL 11.5 [main {fo} N_z 200]: {words[f'S1|main|{fo}|11.5|N200']}")
    # lane words
    RES["lane"] = {}
    for fo in FOOT:
        w0 = words.get(f"S1|main|{fo}", {}).get("word", "NOT EVALUABLE")
        ka_ok = kaN and kaS and kaC1 and kaR and all(words.get(f"S1|main|{fo}", {}).get(x, False) for x in ("KA_E_i_ii", "KA_E_iii", "KA_E_iv"))
        lw = w0 if ka_ok else "NOT EVALUABLE"
        dw = words.get(f"S1|main|{fo}", {}).get("dwarf", "NOT EVALUABLE") if ka_ok else "NOT EVALUABLE"
        w2 = words.get(f"S1|main|{fo}|N200", {}).get("word")
        if w2 is not None and w2 != lw:
            lw = lw + " (NOT RESOLUTION-STABLE)"
        RES["lane"][fo] = dict(word=lw, dwarf=dw, N200=w2, known_answers_ok=ka_ok)
        P(f"LANE WORD [{fo}]: {lw}; dwarf end: {dw}; (N_z 200 word {w2}; known answers {'all PASS' if ka_ok else 'some FAIL'})")
        # f_held change vs C1
        for lM in MASSES:
            for k in KS:
                m = RES["C"].get(f"S1|main|{fo}|{lM}|N400|k{k}"); c1 = RES["C"].get(f"S1|c1|{fo}|{lM}|N400|k{k}")
                if m and c1:
                    P(f"   f_held MAIN - C1 [{fo} {lM} k{k}]: {m['f_held'] - c1['f_held']:+.3f}; outcome MAIN {outcome(m)} C1 {outcome(c1)}; "
                      f"N200 outcome {outcome(RES['C'][f'S1|main|{fo}|{lM}|N200|k{k}']) if f'S1|main|{fo}|{lM}|N200|k{k}' in RES['C'] else None}")
    # MUTATE
    for fo in FOOT:
        m = [RES["C"].get(f"S1|main|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        a1 = [RES["C"].get(f"S1|c1|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        u = [RES["C"].get(f"S1|mu|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        d = [RES["C"].get(f"S1|md|{fo}|{lM}|N400|k{k}") for lM in MASSES for k in KS]
        if all(m) and all(a1):
            ch = [(x["logMb"], x["k"]) for x, y in zip(m, a1) if outcome(x) != outcome(y)]
            hot = all(y["held_heat_per_held"] > 0.05 for y in a1)
            b = bool(ch) or words[f"S1|main|{fo}"]["word"] != words[f"S1|c1|{fo}"]["word"] or hot
            RES[f"MA|{fo}"] = dict(bites=b, outcome_changes=ch, c1_held_hot=hot)
            P(f"MUTATE MA [{fo}] held keeps heat (= C1): outcome changes {ch}; word C1 {words[f'S1|c1|{fo}']['word']} vs MAIN {words[f'S1|main|{fo}']['word']}; C1 held hot {hot} -> {'BITES' if b else 'DOES NOT BITE'}; equals SHK1: {kaC1}")
        if all(u):
            b = all(x["event_rel"] > 1e-8 for x in u)
            RES[f"MU|{fo}"] = b; P(f"MUTATE MU [{fo}] unpaid switch: KA-E (i) fails in every run {b} -> {'BITES' if b else 'DOES NOT BITE'}")
        if all(d):
            b = all(x["ledger"].get("max_held_e", 0) > 0 for x in d)
            ch = [(x["logMb"], x["k"]) for x, y in zip(m, d) if outcome(x) != outcome(y)] if all(m) else None
            RES[f"MD|{fo}"] = dict(bites=b, outcome_changes=ch); P(f"MUTATE MD [{fo}] q heat kept in held zones: held cold fails in every run {b} -> {'BITES' if b else 'DOES NOT BITE'}; outcome changes vs MAIN {ch}")
    RES["words"] = words
    P("Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, "shk3_grade.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "shk3_grade.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

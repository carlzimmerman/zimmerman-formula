#!/usr/bin/env python3
"""SHK1 grader for Parts B and C, MUTATE and KA-E / KA-RES (FROZEN_CRITERIA.md; AMENDMENTS.md).

    python3 -I -B shk1_grade.py RUNDIR SUPPLY_TAG [DUSTJSON]   -> shk1_grade_<SUPPLY_TAG>.out / .json

Reads fluid_runs-style npz/json of arms base, main, m1, m3, dg (N_z 400) and base N_z 200 (KA-RES) for footings canonical,
alt and log M_b 9.4, 10.45. Units G = a0 = M_b = 1 (v_f = 1). Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import shk1_fluid as F                                                                  # noqa: E402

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


def word_B(fpay, pays, rlaw, Rk):
    if fpay >= 0.9:
        return "HEAT PAYS", None
    if fpay < 0.5:
        return "HEAT SHORT", None
    bad = ~pays
    rx = float(rlaw[bad].max()) if bad.any() else None
    if rx is None:
        return "HEAT PAYS", None
    outside_all = bool(np.all(pays[rlaw > rx]))
    return ("HEAT PAYS ONLY OUTSIDE r_x" if outside_all else "HEAT PAYS IN PART"), rx / Rk


def part_B(z, cell, k):
    Rk = cell[f"x_k{k}"]; law = Law(Rk)
    r, rc, dM, Qc, cum, Qmid, gz = geometry(z)
    e = z["e"]; h = z["hirr"]
    rlaw = law.r_of_Q(Qmid)
    gsel = (rlaw >= 0.1 * Rk) & (rlaw <= Rk)
    out = dict(k=k, R_k=Rk, n_graded=int(gsel.sum()), charge_graded=float(dM[gsel].sum()))
    readings = {}
    def one(name, heat, cost, sel, rpos):
        w_ = dM[sel]; pays = heat[sel] >= cost[sel]
        fpay = float(np.sum(w_[pays]) / np.sum(w_)) if sel.any() else float("nan")
        wd, rx = word_B(fpay, pays, rpos[sel], Rk) if sel.any() else ("NOT EVALUABLE", None)
        res = heat[sel] - cost[sel]
        o = np.argsort(res); cw = np.cumsum(w_[o]) / np.sum(w_)
        med_res = float(res[o][np.searchsorted(cw, 0.5)])
        pr = res[pays]; pw = w_[pays]
        if pays.any():
            o2 = np.argsort(pr); cw2 = np.cumsum(pw[o2]) / np.sum(pw); med_res_pay = float(pr[o2][np.searchsorted(cw2, 0.5)])
        else:
            med_res_pay = float("nan")
        def wmed(a):
            oo = np.argsort(a); cc = np.cumsum(w_[oo]) / np.sum(w_); return float(a[oo][np.searchsorted(cc, 0.5)])
        readings[name] = dict(word=wd, f_pay=fpay, r_x_over_Rk=rx, B=float(np.sum(w_ * heat[sel]) / np.sum(w_ * cost[sel])),
                              median_heat=wmed(heat[sel]), median_cost=wmed(cost[sel]), median_residual=med_res,
                              median_residual_paying=med_res_pay)
    c_dsw = law.at(law.psiA, rlaw); c_inf = law.at(law.psiA_inf, rlaw); c_io = law.at(law.c_io, rlaw)
    one("psiA_DSW1 (graded)", e, c_dsw, gsel, rlaw)
    one("psiA with tail", e, c_inf, gsel, rlaw)
    one("inside-out cost", e, c_io, gsel, rlaw)
    one("shock heat h (irreversible) vs psiA_DSW1", h, c_dsw, gsel, rlaw)
    csel = (rc >= 0.1 * Rk) & (rc <= Rk)
    one("own BASE radius r(t0) vs psiA_DSW1", e, law.at(law.psiA, rc), csel, rc)
    out["readings"] = readings
    insel = rlaw <= Rk
    U_in = float(np.sum(dM[insel] * e[insel]))
    out["B_W_noTail"] = U_in / law.EW_in; out["B_W_tail"] = U_in / (law.EW_in + law.EW_tail)
    out["EW_law_in"] = law.EW_in; out["EW_law_tail"] = law.EW_tail; out["U_inside_law_Rk"] = U_in
    med = readings["psiA_DSW1 (graded)"]["median_residual"]
    out["residual_sigma2_over_half"] = (GAM - 1) * med / 0.5
    out["residual_e_over_half"] = med / 0.5
    out["residual_match"] = "MATCHES IN SIZE" if 0.4 <= (GAM - 1) * med <= 0.6 else "DOES NOT MATCH"
    # where the heat sits: e / v_c^2 at the zone (virial ratio), graded zones
    vc2 = gz * rc
    out["median_e_over_vc2"] = float(np.median((e / vc2)[gsel])) if gsel.any() else float("nan")
    return out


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


def main():
    rundir, sup = sys.argv[1], sys.argv[2]
    dustj = sys.argv[3] if len(sys.argv) > 3 else None
    OUT = []; RES = dict(supply=sup, rundir=os.path.relpath(rundir, HERE),
                         criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0])
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
    P(f"SHK1 grade, supply {sup}, runs {os.path.relpath(rundir, HERE)}. Units v_f = 1. kappa = 1/2 FITTED; not theory closed.")
    order = {"HEAT SHORT": 0, "HEAT PAYS IN PART": 1, "HEAT PAYS ONLY OUTSIDE r_x": 2, "HEAT PAYS": 3, "NOT EVALUABLE": -1}
    # ---------------- Part B
    RES["B"] = {}
    for fo in FOOT:
        words = []
        for lM in MASSES:
            L = load(rundir, "base", fo, lM)
            if L is None:
                P(f"[B {fo} {lM}] base run missing"); continue
            z, j = L
            for k in KS:
                b = part_B(z, j["cell"], k); RES["B"][f"{fo}|{lM}|k{k}"] = b
                g = b["readings"]["psiA_DSW1 (graded)"]; words.append(g["word"])
                P(f"[B {fo} logMb {lM} k{k}] status {j['status']}: graded zones {b['n_graded']} (charge {b['charge_graded']:.2f}); "
                  f"median heat e {g['median_heat']:.3f} v_f^2 (e/v_c^2 {b['median_e_over_vc2']:.3f}) vs psi_A {g['median_cost']:.3f}: f_pay {g['f_pay']:.3f} "
                  f"r_x/R_k {g['r_x_over_Rk'] if g['r_x_over_Rk'] is None else round(g['r_x_over_Rk'], 3)} -> {g['word']}; B {g['B']:.3f}; "
                  f"residual median {g['median_residual']:+.3f} (paying {g['median_residual_paying']:+.3f}); (gamma-1) e_res / (v_f^2/2) {b['residual_sigma2_over_half']:+.3f} "
                  f"-> {b['residual_match']}; B_W {b['B_W_noTail']:.3f} (tail {b['B_W_tail']:.3f})")
                for nm, rd in b["readings"].items():
                    if nm.startswith("psiA_DSW1"):
                        continue
                    P(f"      reported [{nm}]: f_pay {rd['f_pay']:.3f} -> {rd['word']}; median heat {rd['median_heat']:.3f} cost {rd['median_cost']:.3f} "
                      f"residual {rd['median_residual']:+.3f}; B {rd['B']:.3f}")
        fw = min(words, key=lambda x: order.get(x, -1)) if words else "NOT EVALUABLE"
        RES["B"][f"{fo}|word"] = fw
        P(f"PART B WORD [{fo}] (worst cell, DSW1 psi_A): {fw}")
    # ---------------- KA-RES
    lo = load(rundir, "base", "canonical", 10.45, 200); hi = load(rundir, "base", "canonical", 10.45, 400)
    if lo and hi:
        cl = part_C(lo[0], lo[1], lo[1]["cell"], 2); ch = part_C(hi[0], hi[1], hi[1]["cell"], 2)
        def med_e_in(z, Rk):
            r, rc, dM, Qc, cum, Qmid, gz = geometry(z); m = rc <= Rk; e = z["e"][m]; w_ = dM[m]
            o = np.argsort(e); cw = np.cumsum(w_[o]) / np.sum(w_); return float(e[o][np.searchsorted(cw, 0.5)])
        el = med_e_in(lo[0], cl["R_k"]); eh = med_e_in(hi[0], ch["R_k"])
        okr = abs(cl["D_k"] / ch["D_k"] - 1) <= 0.10 and abs(el / eh - 1) <= 0.10
        RES["KA_RES"] = dict(D2_N200=cl["D_k"], D2_N400=ch["D_k"], e_N200=el, e_N400=eh, pass_=bool(okr))
        P(f"KA-RES base 10.45 canonical: D_2 {cl['D_k']:.4f} (N 200) vs {ch['D_k']:.4f} (N 400); median e inside R_2 {el:.4f} vs {eh:.4f} -> {'PASS' if okr else 'FAIL'}")
    else:
        RES["KA_RES"] = dict(pass_=False, missing=True); P("KA-RES: run missing -> FAIL")
    # ---------------- Part C and MUTATE
    RES["C"] = {}
    for arm in ("base", "main", "m1", "m3", "dg", "pp"):                 # dg, pp: reported diagnostics (pp = AMENDMENTS A5)
        for fo in FOOT:
            cells = []
            for lM in MASSES:
                L = load(rundir, arm, fo, lM)
                if L is None:
                    continue
                z, j = L
                for k in KS:
                    c = part_C(z, j, j["cell"], k); c["logMb"] = lM; cells.append(c)
                    RES["C"][f"{arm}|{fo}|{lM}|k{k}"] = c
                    P(f"[C {arm} {fo} logMb {lM} k{k}] {c['status']}: S_kin {c['S_kin']:.3f} D_k {c['D_k']:.3f} (last-10% {c['D_last_mean']:.3f} +- {c['D_last_sd']:.3f}) "
                      f"settled {c['settled']} | layout {c['layout_dex']:.3f} dex | f_held {c['f_held']:.3f} | T2 p-support {c['T2_fp']:.3f} | "
                      f"R_hot/R_ta {c['R_hot_over_Rta']:.2f} (R_hot/R_k {c['R_hot_over_Rk']:.2f}) | W_sw {c['W_switch']:.2f} U {c['U_end']:.2f} "
                      f"held {c['held_charge']:.2f} e_res/held {c['residual_e_per_held']:.3f} ((g-1)e_res/(v_f^2/2) {c['residual_sigma2_over_half']:.3f}) | "
                      f"KA-E event {c['event_rel']:.1e} drift {c['drift_rel']:.1e} | events {c['n_events']} order rho(t,Q) {c['switch_order_spearman_t_vs_Q']:.2f} | clip {c['clip_frac']:.1e}")
            if cells:
                wd = lane_word(cells); dw = lane_word([c for c in cells if c["logMb"] == 9.4]) if any(c["logMb"] == 9.4 for c in cells) else "n/a"
                kae = all(c["event_rel"] <= 1e-8 and c["drift_rel"] <= 0.02 for c in cells)
                RES["C"][f"{arm}|{fo}|word"] = wd; RES["C"][f"{arm}|{fo}|dwarf_word"] = dw; RES["C"][f"{arm}|{fo}|KA_E"] = kae
                P(f"WORD [{arm} {fo}]: {wd}; dwarf end (9.4): {dw}; KA-E (event <= 1e-8, drift <= 0.02) {'PASS' if kae else 'FAIL'}")
    # A5 (POST HOC, reported): MAIN resolution, canonical, N_z 200 / 400 / 800
    for lM in MASSES:
        for N in (200, 400, 800):
            L = load(rundir, "main", "canonical", lM, N)
            if L is None:
                continue
            z, j = L
            for k in KS:
                c = part_C(z, j, j["cell"], k); RES["C"][f"A5res|main|canonical|{lM}|N{N}|k{k}"] = c
                P(f"[A5 resolution main canonical logMb {lM} N_z {N} k{k}] settled {c['settled']} D_k {c['D_k']:.3f} layout {c['layout_dex']:.3f} "
                  f"f_held {c['f_held']:.3f} T2 p-support {c['T2_fp']:.3f} held charge {c['held_charge']:.2f} W_sw {c['W_switch']:.2f}")
    # M2 from the dust runs
    if dustj and os.path.exists(dustj):
        d = json.load(open(dustj))
        rows = [o for o in d["rows"]]
        settled_any = any(o[f"k{k}"]["settled"] for o in rows for k in KS)
        RES["M2"] = dict(bites=bool(not settled_any), rows=[(o["footing"], o["logMb"], o["k2"]["S_kin"], o["k3"]["S_kin"]) for o in rows])
        P(f"M2 (no internal-energy dof; dust run, nothing keys, no hot zone): settled in any cell {settled_any} -> {'BITES' if not settled_any else 'DOES NOT BITE'}")
    for fo in FOOT:
        m1 = [RES["C"].get(f"m1|{fo}|{lM}|k{k}") for lM in MASSES for k in KS]
        if all(m1):
            b1 = all(c["event_rel"] > 1e-8 for c in m1)
            RES[f"M1|{fo}"] = b1; P(f"M1 [{fo}] unpaid switch: KA-E (i) fails in every run {b1} -> {'BITES' if b1 else 'DOES NOT BITE'}")
        mm = [RES["C"].get(f"main|{fo}|{lM}|k{k}") for lM in MASSES for k in KS]; m3 = [RES["C"].get(f"m3|{fo}|{lM}|k{k}") for lM in MASSES for k in KS]
        if all(mm) and all(m3):
            keys = ("settled", "in_band", "layout_ok", "f_held_ok", "T2_ok")
            ch = [(a["k"], key) for a, b in zip(mm, m3) for key in keys if a[key] != b[key]]
            b3 = bool(ch) or RES["C"][f"main|{fo}|word"] != RES["C"][f"m3|{fo}|word"]
            RES[f"M3|{fo}"] = dict(bites=b3, changes=ch); P(f"M3 [{fo}] k_th x 3: changes {ch}; word {RES['C'][f'm3|{fo}|word']} vs MAIN {RES['C'][f'main|{fo}|word']} -> {'BITES' if b3 else 'DOES NOT BITE'}")
    P("Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, f"shk1_grade_{sup}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"shk1_grade_{sup}.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

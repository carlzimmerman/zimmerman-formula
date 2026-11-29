#!/usr/bin/env python3
"""SHK1 Part A: independent regrade of VSH1 (closure_2026_11_10/VSH1_viscous_shock_settling) from the final states saved by the
re-run copy (partA_states/*.npz). New code: does not import vsh1.py or its copy. Applies VSH1's FROZEN_CRITERIA.md section 2
(R_ta, hot zone, R_sh, S, SETTLED), KA1-KA4 with KA3 -> KA3' (VSH1 AMENDMENT_A1), MUTATE bites, and the section-5 label.
Compares the six graded runs with VSH1's recorded vsh1_grade.json (R_sh, S, R_ta, z_pass; 1e-6 relative).

    python3 -I -B partA_regrade.py   -> partA_regrade.out / .json
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, json, math, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
VSH = os.path.join(HERE, "..", "..", "closure_2026_11_10", "VSH1_viscous_shock_settling")
ST = os.path.join(HERE, "partA_states")
G53 = 5.0 / 3.0


def state(tag, fo, lM, N=600, nu=1, gam=G53):
    p = os.path.join(ST, f"{tag}_{fo}_{lM}_N{N}_nu{nu:g}_g{gam:.3f}.npz")
    return dict(np.load(p, allow_pickle=True))


def measure(z):
    """VSH1 section 2, re-coded: zone centres, |g| averaged to zones, hot rule, R_sh, S inside r_e*, R_ta, SETTLED."""
    r = z["r"]; v = z["v"]; e = z["e"]; dM = z["dM"]; g = z["g"]; gam = float(z["gam"]); re = float(z["re_star"])
    rin = np.r_[0.0, r[:-1]]; rmid = (r + rin) / 2
    gzone = np.abs((g + np.r_[g[0], g[:-1]]) / 2)
    hot = (gam - 1.0) * e >= 0.05 * rmid * gzone
    Rsh = float(np.max(rmid[hot])) if np.any(hot) else 0.0
    vzone = (v + np.r_[0.0, v[:-1]]) / 2
    ins = rmid <= re
    S = math.sqrt(float(np.sum(dM[ins] * vzone[ins] ** 2)) / float(np.sum(dM[ins] * rmid[ins] * gzone[ins]))) if np.any(ins) else None
    inf = v <= 0.0
    Rta = float(np.max(r[inf])) if np.any(inf) else 0.0
    status = str(z["status"])
    settled = bool(status == "done" and Rsh >= re and S is not None and S <= 0.10)
    ap = float(z["a_pass"]); zpass = (1.0 / ap - 1.0) if np.isfinite(ap) else None
    return dict(R_ta=Rta, R_sh=Rsh, S=S, settled=settled, status=status, r_e_star=re, z_pass=zpass, n_hot_inside_re=int(np.sum(hot & ins)),
                n_inside_re=int(np.sum(ins)), z_stop=1.0 / float(z["a_now"]) - 1.0)


def rel(a, b):
    if a is None or b is None:
        return 0.0 if a == b else float("inf")
    return abs(a - b) / max(abs(b), 1e-300)


def main():
    out = []; R = {}
    def P(s):
        print(s, flush=True); out.append(s)
    ka = json.load(open(os.path.join(HERE, "partA_vsh1_ka.json")))
    rec = {(x["footing"], x["logMb"]): x for x in json.load(open(os.path.join(VSH, "vsh1_grade.json")))["runs"]}
    # KA1 (Noh): thresholds re-applied to the copy's numbers
    k1 = ka["KA1"]
    ok1 = abs(k1["r_shock"] / k1["r_exact"] - 1) <= 0.05 and abs(k1["rho_post"] / 64.0 - 1) <= 0.15 and k1["E_rel"] <= 0.02
    # KA2: no baryons, cold, no hot zone
    m2 = measure(state("KA2", "canonical", 10.5))
    ok2 = m2["status"] == "done" and (G53 - 1) * ka["KA2"]["e_max"] <= 1e-6 and m2["R_sh"] == 0.0
    # KA3' (A1): fluid terms off
    a, b = ka["KA3prime"]["a"]["R_ta"], ka["KA3prime"]["b"]["R_ta"]
    ok3 = abs(a / 88.0 - 1) <= 0.03 and abs(b / 600.0 - 1) <= 0.03
    # KA4 resolution
    lo = measure(state("KA4lo", "canonical", 10.5, N=300)); hi = measure(state("KA4hi", "canonical", 10.5))
    ok4 = hi["R_sh"] > 0 and abs(lo["R_sh"] / hi["R_sh"] - 1) <= 0.10 and lo["settled"] == hi["settled"]
    kas = bool(ok1 and ok2 and ok3 and ok4)
    P(f"KA1 Noh: r_shock {k1['r_shock']:.4f} vs {k1['r_exact']:.4f}, rho_post {k1['rho_post']:.2f} vs 64, E {k1['E_rel']:.2e} -> {'PASS' if ok1 else 'FAIL'}")
    P(f"KA2 Hubble flow: max (g-1)e {(G53 - 1) * ka['KA2']['e_max']:.2e}, R_sh (regraded) {m2['R_sh']:.1f} -> {'PASS' if ok2 else 'FAIL'}")
    P(f"KA3' (A1): R_ta {a:.1f} (88) and {b:.1f} (600) -> {'PASS' if ok3 else 'FAIL'}")
    P(f"KA4: R_sh (regraded) {lo['R_sh']:.1f} (N 300) vs {hi['R_sh']:.1f} (N 600), settled {lo['settled']} / {hi['settled']} -> {'PASS' if ok4 else 'FAIL'}")
    # graded runs
    lab = {}; maxrel = 0.0; diffs = []
    for fo in ("canonical", "alt"):
        st = []
        for lM in (9.0, 10.5, 11.5):
            m = measure(state("grade", fo, lM)); r0 = rec[(fo, lM)]
            dd = {k: rel(m[k], r0[k]) for k in ("R_sh", "S", "R_ta", "z_pass")}
            maxrel = max(maxrel, max(dd.values()))
            if max(dd.values()) > 1e-6:
                diffs.append((fo, lM, dd))
            R[f"grade|{fo}|{lM}"] = dict(regrade=m, recorded={k: r0[k] for k in ("R_sh", "S", "R_ta", "z_pass", "settled")}, rel_diff=dd)
            st.append(m["settled"])
            P(f"[{fo} log M_b {lM}] regraded: R_sh {m['R_sh']:.1f} (VSH1 {r0['R_sh']:.1f}) r_e* {m['r_e_star']:.1f} S {m['S']:.3g} (VSH1 {r0['S']:.3g}) "
              f"R_ta {m['R_ta']:.1f} (VSH1 {r0['R_ta']:.1f}) z_pass {m['z_pass']:.3f} (VSH1 {r0['z_pass']:.3f}) status {m['status']} z_stop {m['z_stop']:.2f} "
              f"-> {'SETTLED' if m['settled'] else 'not settled'}; hot zones inside r_e* {m['n_hot_inside_re']}/{m['n_inside_re']}; max rel diff {max(dd.values()):.1e}")
        lab[fo] = "NO VERDICT" if not kas else ("SETTLES BY SHOCK" if all(st) else "DOES NOT SETTLE")
    # MUTATE
    m1 = [measure(state("M1", "canonical", lM)) for lM in (9.0, 10.5, 11.5)]
    m2s = [measure(state("M2", "canonical", lM)) for lM in (9.0, 10.5, 11.5)]
    m3 = measure(state("M3", "canonical", 11.5))
    b1 = not any(x["settled"] for x in m1); b2 = not any(x["settled"] for x in m2s); b3 = not m3["settled"]
    P(f"MUTATE (regraded): M1 heat removed {'BITES' if b1 else 'DOES NOT BITE'} (statuses {[x['status'] for x in m1]}); M2 no baryons "
      f"{'BITES' if b2 else 'DOES NOT BITE'}; M3 stopped at z 6 {'BITES' if b3 else 'DOES NOT BITE'} (R_sh {m3['R_sh']:.1f}, S {m3['S']:.2f})")
    allbite = b1 and b2 and b3
    if kas and allbite and all(v == "SETTLES BY SHOCK" for v in lab.values()):
        word = "CONFIRMED" if maxrel <= 1e-6 else "CONFIRMED, NUMBERS DIFFER"
    else:
        word = "NOT CONFIRMED"
    P(f"Part A labels under VSH1's criteria + A1 (independent regrade): canonical {lab['canonical']}, alt {lab['alt']}; known answers {'ALL PASS' if kas else 'FAIL'}; "
      f"MUTATE all bite {allbite}; largest relative difference from VSH1's record {maxrel:.1e} -> PART A WORD: {word}")
    vg = json.load(open(os.path.join(HERE, "partA_vsh1_grade.json")))
    vf = [x.get("visc_heat_frac") for x in vg["runs"]]
    P(f"Reported: physical-viscosity share of the heat in the re-run graded runs {['%.2f' % x for x in vf]} (VSH1: 0.79 / 0.28 / 0.13 per mass)")
    P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
    R.update(dict(labels=lab, known_answers_pass=kas, mutate_bites=dict(M1=b1, M2=b2, M3=b3), max_rel_diff=maxrel, word=word, diffs=diffs))
    json.dump(R, open(os.path.join(HERE, "partA_regrade.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "partA_regrade.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()

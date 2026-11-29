#!/usr/bin/env python3
"""PAY1 stage A payers (FROZEN_CRITERIA.md section 2 'Other payers', section 3 payer words). SI table for log10(M_b/Msun) =
9.4, 10.45, 10.7, 10.9 on both footings at X_s = 59.5 and 20.96, reading D_vir (eps0 units) from pay1_ledger.json.
  eps0 = G M_b^2 / r_M, r_M = sqrt(G M_b / a0); E_vac = (16 pi / 3) x_t^3 eps0 (kappa = 1/2);
  (a) baryons' own binding, at most 0.294 G M_b^2 / R_d (exponential disc), r_M / R_d = 2 and 10;
  (b) supernovae at full coupling, 1e44 J per 100 Msun of M_b (FROM MEMORY, PROVISIONAL; an upper bound).
Word (section 3): SUFFICIENT if payer >= D_vir at X_s = 59.5 for all four masses on both footings, else SHORT (x n), n the largest D_vir / payer.
  python3 -I pay1_payers.py -> pay1_payers.json / .out
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
G, MSUN, MPC = 6.6743e-11, 1.98892e30, 3.0856775814913673e22
KPC = MPC / 1e3
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
L = json.load(open(os.path.join(HERE, "pay1_ledger.json")))
tab = {r["Xs"]: r for r in L["main"]["table"]}
P("PAY1 payers (SI). kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
P(f"D_vir from pay1_ledger.json (eps0 units): X_s 59.5: {tab[59.5]['D_vir']:.10g}; X_s 20.96: {tab[20.96]['D_vir']:.10g}")
rows = []
for ft, a0 in FOOT.items():
    for lM in (9.4, 10.45, 10.7, 10.9):
        Mb = 10 ** lM * MSUN; rM = math.sqrt(G * Mb / a0); eps0 = G * Mb ** 2 / rM; vf = (G * Mb * a0) ** 0.25
        for Xs in (59.5, 20.96):
            t = tab[Xs]; Dv = t["D_vir"] * eps0; Ev = 16 * math.pi / 3 * t["xt"] ** 3 * eps0
            bind = {str(k): 0.294 * G * Mb ** 2 / (rM / k) for k in (2, 10)}
            sn = Mb / (100 * MSUN) * 1e44
            row = dict(footing=ft, logMb=lM, Xs=Xs, r_M_kpc=rM / KPC, v_f_kms=vf / 1e3, eps0_J=eps0, D_vir_J=Dv, E_vac_J=Ev, f_vac=Dv / Ev,
                       binding_J=bind, SN_J=sn, ratio_binding={k: v / Dv for k, v in bind.items()}, ratio_SN=sn / Dv, ratio_vac=Ev / Dv)
            rows.append(row)
            P(f"[{ft}] log M_b {lM:5.2f} X_s {Xs:6.2f}: r_M {rM/KPC:7.3f} kpc, v_f {vf/1e3:6.1f} km/s, eps0 {eps0:.4e} J, D_vir {Dv:.4e} J, E_vac {Ev:.4e} J (f_vac {Dv/Ev:.3e}); "
              f"binding (r_M/R_d = 2) {bind['2']:.4e} J = {bind['2']/Dv:.4f} D_vir, (= 10) {bind['10']:.4e} J = {bind['10']/Dv:.4f} D_vir; SN {sn:.4e} J = {sn/Dv:.4f} D_vir")
words = {}
def wordof(key):
    sel = [r for r in rows if r["Xs"] == 59.5]
    ratios = [key(r) for r in sel]
    if all(x >= 1 for x in ratios): return "SUFFICIENT", min(ratios)
    return f"SHORT (x {max(1 / x for x in ratios):.4g})", min(ratios)
for name, key in (("binding r_M/R_d = 2", lambda r: r["ratio_binding"]["2"]), ("binding r_M/R_d = 10", lambda r: r["ratio_binding"]["10"]),
                  ("supernovae (1e44 J / 100 Msun, PROVISIONAL)", lambda r: r["ratio_SN"]), ("vacuum energy inside x_t (information; not a section 2 payer)", lambda r: r["ratio_vac"])):
    w, mn = wordof(key); words[name] = dict(word=w, min_ratio_at_59p5=mn)
    P(f"payer {name}: {w} (smallest payer / D_vir at X_s 59.5 over the 8 cases: {mn:.4g})")
P("(c) the infall itself is D_vir and D_ta (pay1_ledger.json); no word.")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
json.dump(dict(lane="PAY1", stage="A", script="pay1_payers.py", rows=rows, words=words, note="kappa = 1/2 FITTED; not theory closed. Adopts nothing."),
          open(os.path.join(HERE, "pay1_payers.json"), "w"), indent=1)
open(os.path.join(HERE, "pay1_payers.out"), "w").write("\n".join(OUT) + "\n")

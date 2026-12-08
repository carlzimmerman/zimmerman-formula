#!/usr/bin/env python3
"""TAS1 shape test (criteria section 5), physics bill and cosmic budget (section 7), from tas1_clusters.json and
tas1_lens.json. Arithmetic only; no grader is called.
    python3 -I -B tas1_report.py   -> tas1_report.out / tas1_report.json
RTG13's SI excess (closure_2026_12_03/RTG13_red_team_cluster_shear/RESULT.md section 6) is quoted, not re-stacked.
Carl's idea (2026-12-08). kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import tas1_shell as TS
OUT = []; say = lambda s="": (print(s, flush=True), OUT.append(s))
G, C, MSUN, MPC = 6.67430e-11, 2.99792458e8, 1.98847e30, 3.0856775814913673e22
KGM2 = 2.0885e-3 / 1e12                                    # Msun / Mpc^2 -> kg m^-2 (1 Msun/pc^2 = 2.0885e-3 kg m^-2)
CJ = json.load(open(os.path.join(HERE, "tas1_clusters_fallback.json"))); LJ = json.load(open(os.path.join(HERE, "tas1_lens.json")))
W = 0.2
# RTG13 section 6: R (Mpc), excess (kg m^-2), sigma
EXC = {"h0672": [(1.711, 3.71e-2, 1.2e-2), (2.488, 4.80e-2, 9.4e-3)], "h0686": [(1.711, 3.13e-2, 1.2e-2), (2.488, 4.44e-2, 9.3e-3)]}
LOG = CJ["log_M3"]
def shell_stack(h, fs, eta, thick=False):
    rows = [v for k, v in LOG.items() if k.startswith(h + "|")]; out = []
    for R, _, _ in EXC[h]:
        vals = [(TS.dsig_thick(R, fs * v["rta_mpc"], eta * v["Mta_msun"], W) if thick else TS.dsig_thin(R, fs * v["rta_mpc"], eta * v["Mta_msun"])) for v in rows]
        out.append(float(np.mean(vals)) * KGM2)
    return out, len(rows)
RES = dict(shape={}, bill={}, budget={})
fits = {k: v["fitted"] for k, v in CJ["fits"].items() if v["fitted"]}
pts = sorted({tuple(v["shell"]) for v in fits.values()})
say("SHAPE TEST (criteria section 5): the shell's own DeltaSigma on M3 (thin closed form, centred, equal weights) against RTG13's SI excess")
for sh in pts:
    for h in ("h0672", "h0686"):
        s, n = shell_stack(h, *sh); st, _ = shell_stack(h, *sh, thick=True)
        (R1, e1, s1), (R2, e2, s2) = EXC[h]; ro = e2 / e1; sro = ro * math.hypot(s1 / e1, s2 / e2)
        rsh = s[1] / s[0] if s[0] != 0 else float("inf"); res = [(e1 - s[0]) / s1, (e2 - s[1]) / s2]
        ok = abs(rsh - ro) <= 2 * sro and all(abs(x) <= 2 for x in res)
        say(f"  shell {sh} {h} (n {n}): shell {s[0]:+.3e} / {s[1]:+.3e} kg m^-2 at {R1} / {R2} Mpc (thick w 0.2: {st[0]:+.3e} / {st[1]:+.3e}); "
            f"excess {e1:.2e} / {e2:.2e}; ratio outer/inner shell {rsh:+.2f} vs observed {ro:.2f} +- {sro:.2f}; residuals {res[0]:+.1f} / {res[1]:+.1f} sigma -> {'REPRODUCES' if ok else 'DOES NOT REPRODUCE'}")
        RES["shape"][f"{sh}|{h}"] = dict(shell=s, shell_thick=st, ratio_shell=rsh, ratio_obs=ro, ratio_sig=sro, resid=res, word="REPRODUCES" if ok else "DOES NOT REPRODUCE")
# the outside-only limit (any shell inside both radii)
say(f"  any shell inside 1.711 Mpc: ratio fixed at (1.711 / 2.488)^2 = {(1.711 / 2.488) ** 2:.3f}")
# ---------------- bill
say(""); say("PHYSICS BILL at each fitted point (M3's median cluster; lens bins from tas1_lens.json)")
rhoc = 3 * (67.4e3 / MPC) ** 2 / (8 * math.pi * G); rde = 0.685 * rhoc
ra = np.array([v["rta_mpc"] for k, v in LOG.items() if k.startswith("h0672|")]); ma = np.array([v["Mta_msun"] for k, v in LOG.items() if k.startswith("h0672|")])
sysm = [("M3 median cluster", float(np.median(ra)), float(np.median(ma)))] + [(f"lens bin {b['bin']}", b["r_ta"], b["Mta"]) for b in LJ.get("bins", [])]
for sh in pts:
    fs, eta = sh; say(f"  shell (f_s {fs}, eta {eta}):")
    for nm, rta, Mta in sysm:
        rs = fs * rta * MPC; Ms = eta * Mta * MSUN; Sig = Ms / (4 * math.pi * rs ** 2); rho = Ms / (4 * math.pi * rs ** 2 * W * rs)
        g = G * (Mta * MSUN + Ms / 2) / rs ** 2; T = Sig * g * rs / 2; Tde = rde * C ** 2 * W * rs; Ede = rde * 4 / 3 * math.pi * rs ** 3
        say(f"    {nm}: r_ta {rta:.2f} Mpc, r_s {fs * rta:.3f} Mpc, M_ta {Mta:.3e}, M_s {Ms / MSUN:.3e} Msun; Sigma_s {Sig:.2e} kg m^-2 ({Sig / 2.0885e-3:.2f} Msun/pc^2); "
            f"rho_s {rho:.2e} kg m^-3 = {rho / rhoc:.1f} rho_crit = {rho / rde:.1f} rho_DE; tension needed {T:.2e} N/m vs rho_DE c^2 x thickness {Tde:.2e} N/m (ratio {T / Tde:.1e}); "
            f"M_s c^2 / (dark energy inside r_s) {Ms / Ede:.1f}")
        RES["bill"][f"{sh}|{nm}"] = dict(r_s_mpc=fs * rta, M_s=Ms / MSUN, Sigma=Sig, rho=rho, rho_over_crit=rho / rhoc, tension=T, tension_de=Tde, Ms_over_DE_inside=Ms / Ede)
# ---------------- budget
say(""); say("COSMIC BUDGET: Omega_shell = eta x Omega_m x F, F = fraction of matter inside some system's turnaround radius, F in [0.3, 1]")
OM = 0.0493 * 6.364
for sh in pts:
    lo, hi = sh[1] * OM * 0.3, sh[1] * OM * 1.0; RES["budget"][str(sh)] = dict(lo=lo, hi=hi, Omega_m=OM)
    say(f"  eta {sh[1]}: Omega_shell {lo:.3f} to {hi:.3f} (Omega_m {OM:.4f}, the grader's own r_ta constants; Omega_DE 0.685); as a fraction of Omega_m: {lo / OM:.2f} to {hi / OM:.2f}")
json.dump(RES, open(os.path.join(HERE, "tas1_report.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "tas1_report.out"), "w").write("\n".join(OUT) + "\n")

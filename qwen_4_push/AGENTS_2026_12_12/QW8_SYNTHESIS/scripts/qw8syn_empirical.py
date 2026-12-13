#!/usr/bin/env python3
"""QW8_SYNTHESIS — L6, the empirical map (S14).

One independently implemented reproduction (the SPARC law arm, the record's own QX8
convention, 175 galaxies) plus the arithmetic of the cited rows of the other four arms.
No refitting of any record number; no footing is pooled.

Run:  python3 -B scripts/qw8syn_empirical.py
 ->   qw8syn_empirical.out + qw8syn_empirical_results.json

Convention (verbatim from QW7_RAR_EVIDENCE/scripts/rar_qx8_convention.py, commit d3fe42681f,
re-implemented here and cited, not run in place): one U_d per galaxy on {0.30..1.20 step 0.01};
U_b = 1.4 U_d; mask GB > 0, GO > 0, Vobs > 0; weights W = 1/(eV/Vobs)^2; pooled weighted rms
sqrt(sum W r^2 / sum W); law g_law = 0.5 gb + sqrt(0.25 gb^2 + a0 gb).
"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "sparc_data")
KMS2 = 1e6 / 3.0856775814913673e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2)
GRID = np.linspace(0.40e-10, 2.50e-10, 121)

OUT = []
RES = {"lane": "QW8_SYNTHESIS", "script": "scripts/qw8syn_empirical.py", "checks": {}}


def say(s=""):
    OUT.append(s)
    print(s, flush=True)


def chk(cid, name, ok, detail, numbers=None):
    RES["checks"][cid] = dict(name=name, ok=bool(ok), detail=detail, numbers=numbers or {})
    say("  %-5s %-62s %s" % (cid, name, "PASS" if ok else "**FAIL**"))
    say("        " + detail)


def law(gb, a0):
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + a0 * np.maximum(gb, 0.0))


def load():
    gals = []
    files = sorted(x for x in os.listdir(DATA) if x.endswith("_rotmod.dat"))
    for f in files:
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        r, V, eV, Vg, Vd, Vb = (d[:, i] for i in range(6))
        if len(r) < 3:
            continue
        r = r[r > 0]
        m = np.ones(len(r), bool)
        go = KMS2 * V[m] ** 2 / r
        gas = KMS2 * np.sign(Vg[m]) * Vg[m] ** 2 / r
        disk = KMS2 * Vd[m] ** 2 / r
        bul = KMS2 * Vb[m] ** 2 / r
        w = (np.clip(V[m], 1, None) / np.clip(eV[m], 1, None)) ** 2
        gals.append((go, gas, disk, bul, w))
    return gals, len(files)


def stats(gals, a0):
    num = den = 0.0
    for go, gas, disk, bul, w in gals:
        gb = gas[None, :] + UPS[:, None] * (disk[None, :] + 1.4 * bul[None, :])
        ok = (gb > 0) & (go > 0)[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            R = np.where(ok, np.log10(go)[None, :] - np.log10(law(gb, a0)), 0.0)
        W = np.where(ok, w[None, :], 0.0)
        r2 = (W * R * R).sum(1) / np.maximum(W.sum(1), 1e-300)
        j = int(np.argmin(r2))
        num += W[j].sum() * r2[j]
        den += W[j].sum()
    return math.sqrt(num / den)


say("=" * 108)
say("QW8_SYNTHESIS — L6, the empirical map (S14)   [qwen_4_push wave 2026-12-12]")
say("=" * 108)

gals, nfiles = load()
say("\ndata: %d rotmod files, %d galaxies loaded, %d rows"
    % (nfiles, len(gals), sum(len(g[0]) for g in gals)))
RES["data"] = dict(files=nfiles, galaxies=len(gals), rows=int(sum(len(g[0]) for g in gals)))

REC_CAN = 0.05408747413646312
REC_ALT = 0.05371797229149055
sc = stats(gals, A0["canonical"])
sa = stats(gals, A0["alt"])
ss = [stats(gals, a) for a in GRID]
i = int(np.argmin(ss))
say("  S(canonical) = %.10f   record %.14f   diff %+.2e" % (sc, REC_CAN, sc - REC_CAN))
say("  S(alt)       = %.10f   record %.14f   diff %+.2e" % (sa, REC_ALT, sa - REC_ALT))
say("  a0* = %.4e  Smin = %.6f  (record addendum: a0* 1.0475e-10, Smin 0.053464)"
    % (GRID[i], ss[i]))
chk("S14a", "the SPARC law arm reproduces 0.05408747413646312 (canonical) / 0.05371797229149055 (alt)",
    abs(sc - REC_CAN) <= 1e-6 and abs(sa - REC_ALT) <= 1e-6,
    "canonical %.10f (diff %+.2e), alt %.10f (diff %+.2e); a0* %.4e"
    % (sc, sc - REC_CAN, sa, sa - REC_ALT, GRID[i]),
    dict(S_can=sc, S_alt=sa, S_can_record=REC_CAN, S_alt_record=REC_ALT,
         a0star=float(GRID[i]), Smin=float(ss[i])))

# SLACS: the record's identity test (QW6_SLACS_SERSIC_IMF 1): 60.5% and 1-(1-0.310)/1.75 are one number
f_chab, f_salp = 0.605, 0.310
ident = 1 - (1 - f_salp) / 1.75
say("\n  SLACS identity: 1-(1-0.310)/1.75 = %.6f vs the datum 60.5%% (diff %.2e)"
    % (100 * ident, ident - f_chab))
# the direct map and its ceilings (record numbers, arithmetic checked)
f_member_can, f_member_alt = 1.096, 1.142       # percent, QW5_LENS_Q2 q2 = 0 baseline
ceil_salp_can, ceil_salp_alt = 30.214, 30.559   # percent, QW7_G10C_IMF_CEILING
ceil_chab_can, ceil_chab_alt = 27.606, 30.478   # percent, QW6_SLACS_SERSIC_IMF (n=2.5..)
ratios = dict(member_to_data_can=60.5 / f_member_can, member_to_data_alt=31.0 / f_member_alt,
              target_over_ceiling_can=31.0 / ceil_salp_can, target_over_ceiling_alt=31.0 / ceil_salp_alt,
              short_points_can=31.0 - ceil_salp_can, short_points_alt=31.0 - ceil_salp_alt)
say("  SLACS map: member %.3f%%/%.3f%% vs data 60.5%%/31.0%% => %.1fx / %.1fx"
    % (f_member_can, f_member_alt, ratios["member_to_data_can"], ratios["member_to_data_alt"]))
say("  SLACS ceiling: Salpeter %.3f%%/%.3f%% vs 31.0%% => %.4f / %.4f (short %.2f / %.2f points)"
    % (ceil_salp_can, ceil_salp_alt, ratios["target_over_ceiling_can"], ratios["target_over_ceiling_alt"],
       ratios["short_points_can"], ratios["short_points_alt"]))
chk("S14b", "SLACS identity + the map/ceiling arithmetic",
    abs(ident - f_chab) <= 1e-3 and abs(ratios["target_over_ceiling_can"] - 1.0260) <= 5e-4
    and abs(ratios["target_over_ceiling_alt"] - 1.0144) <= 5e-4
    and abs(ratios["member_to_data_can"] - 55.20) <= 0.05,
    "identity %.6f (diff %.1e); target/ceiling %.4f / %.4f; member/data %.2fx / %.2fx"
    % (ident, ident - f_chab, ratios["target_over_ceiling_can"], ratios["target_over_ceiling_alt"],
       ratios["member_to_data_can"], ratios["member_to_data_alt"]),
    dict(identity=ident, ratios=ratios))

# clusters G13a and the MW K_z: arithmetic on the record's printed rows
Z_can, Z_alt, Z_line = 4.408, 4.407, 2.0
Kz_flu_can, Kz_flu_alt, Kz_meas, Kz_sig = 86.75, 90.18, 66.4, 2.2
Kz_car_can, Kz_car_alt = 68.68, 69.63
err = dict(Z_ratio_can=Z_can / Z_line, Z_ratio_alt=Z_alt / Z_line,
           Kz_err_can=(Kz_flu_can - Kz_meas) / Kz_sig, Kz_err_alt=(Kz_flu_alt - Kz_meas) / Kz_sig,
           Kz_car_err_can=(Kz_car_can - Kz_meas) / Kz_sig, Kz_car_err_alt=(Kz_car_alt - Kz_meas) / Kz_sig)
say("\n  G13a: Z = %.3f/%.3f vs %.1f => %.3fx / %.3fx" % (Z_can, Z_alt, Z_line, err["Z_ratio_can"], err["Z_ratio_alt"]))
say("  MW K_z: fluid %.2f/%.2f vs %.1f +- %.1f => %.2f / %.2f errors" % (Kz_flu_can, Kz_flu_alt, Kz_meas, Kz_sig, err["Kz_err_can"], err["Kz_err_alt"]))
say("  MW K_z: carrier %.2f/%.2f => %.2f / %.2f errors" % (Kz_car_can, Kz_car_alt, err["Kz_car_err_can"], err["Kz_car_err_alt"]))
chk("S14c", "G13a Z and MW K_z arithmetic on the record's own rows",
    abs(err["Z_ratio_can"] - 2.204) <= 5e-3 and abs(err["Z_ratio_alt"] - 2.2035) <= 5e-3
    and abs(err["Kz_err_can"] - 9.25) <= 5e-2 and abs(err["Kz_err_alt"] - 10.81) <= 5e-2
    and abs(err["Kz_car_err_can"] - 1.036) <= 5e-3 and abs(err["Kz_car_err_alt"] - 1.468) <= 5e-3,
    "Z %.3fx/%.3fx; K_z errors fluid %.2f/%.2f, carrier %.2f/%.2f"
    % (err["Z_ratio_can"], err["Z_ratio_alt"], err["Kz_err_can"], err["Kz_err_alt"],
       err["Kz_car_err_can"], err["Kz_car_err_alt"]),
    dict(Z=err, Kz=err))

say("\n  footing bookkeeping: canonical a0 = %.6e, alt a0 = %.6e (printed separately, never pooled)"
    % (A0["canonical"], A0["alt"]))
RES["footings"] = dict(canonical=A0["canonical"], alt=A0["alt"])

npass = sum(1 for c in RES["checks"].values() if c["ok"])
RES["summary"] = dict(pass_=npass, total=len(RES["checks"]),
                      failed=[k for k, c in RES["checks"].items() if not c["ok"]])
say("\n  checks: %d/%d PASS" % (npass, len(RES["checks"])))
RES["termination"] = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
                      "adopts nothing; changes no gate word.")
with open(os.path.join(LANE, "qw8syn_empirical.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n\n" + RES["termination"] + "\n")
with open(os.path.join(LANE, "qw8syn_empirical_results.json"), "w") as fh:
    json.dump(RES, fh, indent=1)
    fh.write("\n")
say("\nwrote qw8syn_empirical.out and qw8syn_empirical_results.json")

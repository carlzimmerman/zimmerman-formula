#!/usr/bin/env python3
"""ARA7 -- the kernel-only draws first (coordinator's priority, 2026-12-03): screen none, coupling one-field AQUAL and QUMOND-type,
content none, clock off; kernels mu_2, mu_3, mu_4, mu_5, mu_10, beta-QUMOND 2.5, the owner's original mu_exp = 1 - exp(-x), with
nu_RAR and simple as references. Calibration (ara7_engine.calibrate, FROZEN_CRITERIA section 4) runs first; no row is printed if it
fails.

Per draw: H0 ((yq)' >= 0, q = 1 - mu), G1 (Park quadrupole: ARA2's AQUAL solver / KT7's QUMOND integral, primary field 1.778e-10),
G3 (planets: monopole from CW1's multipoles with the kernel's nu, STAND-IN for AQUAL; tide (2/3) Q2 r), G6 (QUOTED / BRACKETED, the
G6 lane), R (QUOTED, STANDING.md), G2 (the frozen G2 estimator e4.one_seed, [total-mass, corrected]) and POST HOC beside the gates:
ARA5's pipeline gamma_inf (ara5.py's pipe_gamma, exec'd read-only, mu-averaged boost as ARA5 does for M1), the seven binned r_b on the
DR4 pairs (ARA5's catalogue-pair route), the pooled binned excess (inverse-variance weighted mean of the seven r_b, as ARA5's T2a),
D1's cleanest-third line, and D2's (a') word. The registered label is UNDECIDED: G15 NOT DECIDED for every draw.
POST HOC lines are never gates. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B ara7_kernel_only.py
"""
import contextlib
import io
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ara7_engine as EN  # noqa: E402

P = EN.P
FOOT = EN.FOOT
GH = {"canonical": (1.1375, 0.0629), "alt": (1.1575, 0.0572)}          # registered gamma-hat, total sigma (outcome_map_dr4.out)
GH_FIT = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
CLEAN = {"canonical": (1.065, 0.065), "alt": (1.0775, 0.059)}           # cleanest RUWE third (coordinator's numbers, DR4BT1)
LAB = {"canonical": (1.1887, 0.9727), "alt": (1.1716, 1.0201)}          # screened excluded at >=, law-first excluded at <=


# ---- the owner's original mu_exp = 1 - exp(-x) (AQUAL): y = x (1 - e^-x), nu - 1 = 1 / expm1(x)
_xx = np.logspace(-9, 2.85, 400001)
_ly = np.log(_xx * (-np.expm1(-_xx)))
_ln = np.log(1.0 / np.expm1(_xx))


def _nm1_exp(y):
    y = np.maximum(np.asarray(y, float), 1e-300); ly = np.log(y)
    out = np.exp(np.interp(ly, _ly, _ln))
    lo = ly < _ly[0]; hi = ly > _ly[-1]
    out = np.where(lo, 1 / np.sqrt(y) - 0.5, out)
    out = np.where(hi, np.exp(-np.minimum(y, 745.0)), out)
    return out


EN.KER["mu_exp"] = EN.Kernel("mu_exp", _nm1_exp, lambda x: -np.expm1(-np.asarray(x, float)))
EN.FiltSolver.gamma_avg = EN.A5["Solver"].gamma_avg      # CW1's l = 0 average (ara5.py line 118), as ARA5's M1 pipeline route uses
KLIST = ["mu_2", "mu_3", "mu_4", "mu_5", "mu_10", "beta_2.5", "mu_exp", "nu_RAR", "simple"]
if len(sys.argv) > 1:
    KLIST = sys.argv[1].split(",")
TAG = ("_" + sys.argv[1].replace(",", "_")) if len(sys.argv) > 1 else ""

# ---- ARA5's pipeline gamma_inf (ara5.py lines 380-399, exec'd read-only into ARA5's namespace)
_src = open(EN._A5).read()
_seg = _src[_src.index("rng = np.random.default_rng(20261216)"):_src.index("# T2b / CW1 K6")]


def ara5_pipe_setup():
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(_seg, EN._A5, "exec"), EN.A5)


def avg_boost_fun(kname, coupling, foot):
    k = EN.KER[kname]; a0 = EN.A0G2[foot]
    if coupling == "QUMOND":
        s = EN.fsolver(k, foot, 0.0, EN.A0G2)
        return lambda pop: np.sqrt(np.maximum(s.gamma_avg(pop["r3d"] / np.sqrt(EN.wbp.G * pop["Mtx"] / a0)), 0.0))
    tab = EN.aqual_table(k, foot)
    w = np.sin(tab["th"]) * np.gradient(tab["th"])
    Bav = (tab["Br"] * w[None, :]).sum(1) / w.sum()
    def f(pop):
        y = EN.wbp.G * pop["Mtx"] / pop["r3d"] ** 2 / a0
        return np.sqrt(np.maximum(np.interp(np.log10(np.clip(y, 1e-9, 1e9)), tab["ly"], Bav), 0.0))
    return f


def g6_kernel(kname, foot):
    if kname == "mu_exp":
        lo = [min(a, b) for a, b in zip(EN.G6Q[foot]["mu_2"], EN.G6Q[foot]["simple"])]
        w, nex = EN.g6_row_word(lo)
        return w, f"BRACKETED between mu_2 and simple (deep regime: mu_exp's nu = y^-1/2 + 1/4 + ...; both quoted 9/9); cellwise min excluded {nex}/9", "BRACKETED"
    return EN.g6_unscreened(kname, foot)


R_QUOTE = {
    "mu_n": "QUOTED STANDING.md:387 (coordinator's 386): with a0 and disc M/L profiled, mu_10 and every Cassini-safe mu_n (n >= 3) lose to nu_RAR on SPARC in >= 99.8 % of paired galaxy resamples; STANDING.md:389 (f28): the Cassini boundary is n = 4 and the galaxy data reject every n >= 3",
    "mu_2": "QUOTED STANDING.md:389 (f28): Cassini boundary n = 4 (mu_2 is not Cassini-safe); galaxy data reject n >= 3 only",
    "mu_exp": "QUOTED STANDING.md:387: mu_exp vs nu_RAR on SPARC is UNDECIDED (f21's fixed-footing 7.5 sigma withdrawn as a rejection)",
    "beta_2.5": "QUOTED CT2 step 1 row 4 / D7c README: the beta >= 2.5 members pass the graded SPARC statistic (worst z -1.5 to -1.9), the summed-dchi2 statistic disfavours them at z -5.5 to -5.8 / -4.8 to -5.2; 'not the law'",
    "nu_RAR": "the record's law (reference)", "simple": "form B's law (reference)",
}


def main():
    t0 = time.time()
    P("ARA7 kernel-only draws (screen none, content none, clock off). The registered DR4 label is UNDECIDED; G15 NOT DECIDED for every draw.")
    # calibration first: the engine's calibration record must exist, read PASS, carry no twin and match this engine source
    import hashlib
    cj = os.path.join(HERE, "ara7_calibration.json")
    while not os.path.exists(cj):
        time.sleep(5)
    C = json.load(open(cj))
    sha = hashlib.sha256(open(os.path.join(HERE, "ara7_engine.py"), "rb").read()).hexdigest()
    ok = bool(C["pass_"]) and C["twin"] == "" and C["engine_sha256"] == sha
    P(f"calibration record ara7_calibration.json: pass {C['pass_']}, twin '{C['twin']}', engine sha256 match {C['engine_sha256'] == sha}")
    if not ok:
        P("CALIBRATION FAILED: no kernel row is evaluated.")
        open(os.path.join(HERE, "ara7_kernel_only.out"), "w").write("\n".join(EN.OUTP) + "\n")
        return 1
    P("\n== ARA5 pipeline setup (model medians, 4 realisations; read-only exec)")
    ara5_pipe_setup()
    rows = []
    for kname in KLIST:
        k = EN.KER[kname]
        h0 = EN.gate_H0(k)
        for cpl in ("AQUAL", "QUMOND"):
            r = dict(kernel=kname, coupling=cpl, H0=h0)
            if cpl == "AQUAL":
                q2 = [EN.g1_aqual(k, f)[0] for f in FOOT]
            else:
                q2 = [EN.g1_qumond(k, f, 0.0) for f in FOOT]
            r["G1_overPark"] = [x / EN.PARK for x in q2]
            r["G1"] = "PASSES" if all(x <= EN.PARK for x in q2) else "FAILS"
            g3 = [EN.g3_qumond(k, f, 0.0, q2[i]) for i, f in enumerate(FOOT)]
            r["G3_ratios"] = {f: {nm: (g3[i][nm][0] / g3[i][nm][2], g3[i][nm][1] / g3[i][nm][2]) for nm in ("Mars", "Saturn")} for i, f in enumerate(FOOT)}
            r["G3"] = "PASSES" if all(max(m, t) <= b for gi in g3 for m, t, b in gi.values()) else "FAILS"
            r["G6"] = [g6_kernel(kname, f) for f in FOOT]
            r["R"] = R_QUOTE.get(kname, R_QUOTE["mu_n"] if kname.startswith("mu_") else "")
            spec = dict(kind="aqual" if cpl == "AQUAL" else "qumond", kernel=kname)
            gg, v1 = EN.g2_run({"d": spec})
            r["G2_interval"] = gg["d"]; r["G2"] = EN.g2_word(gg["d"]); r["V1"] = v1
            pg = {}
            for f in FOOT:
                g, s_, each = EN.A5["pipe_gamma"](f, avg_boost_fun(kname, cpl, f))
                pg[f] = (g, s_)
            r["gamma_ara5"] = pg
            rd = EN.readings(spec)
            r["read"] = rd
            for f in FOOT:
                rb = np.array(rd[f]["rb"]); w = 1 / EN.E4.RB_SIG ** 2
                rd[f]["pooled_excess"] = float(np.sum(rb * w) / np.sum(w))
            rows.append(r)
            P(f"  done {kname} {cpl} ({time.time() - t0:.0f} s)")
    # ---- print the table
    P("\n== KERNEL-ONLY ROWS (gates in order; POST HOC lines beside, never gates)")
    for r in rows:
        P(f"\n-- {r['kernel']} | {r['coupling']} | screen none | content none | clock off")
        P(f"   H0 (clock inertia, applies only if the kernel is carried by a dynamical clock): {r['H0'][0]} ({r['H0'][1]})")
        P(f"   G1 |Q2| / Park: {r['G1_overPark'][0]:.3g} / {r['G1_overPark'][1]:.3g} -> {r['G1']}")
        g3 = r["G3_ratios"]
        P(f"   G3 (monopole / tide over bound) Mars {g3['canonical']['Mars'][0]:.2g} / {g3['canonical']['Mars'][1]:.2g}, Saturn {g3['canonical']['Saturn'][0]:.2g} / {g3['canonical']['Saturn'][1]:.2g} (can); "
          f"Mars {g3['alt']['Mars'][0]:.2g} / {g3['alt']['Mars'][1]:.2g}, Saturn {g3['alt']['Saturn'][0]:.2g} / {g3['alt']['Saturn'][1]:.2g} (alt) -> {r['G3']}")
        P(f"   G6: {r['G6'][0][0]} can ({r['G6'][0][1]}); {r['G6'][1][0]} alt" + ("  [AQUAL row as STAND-IN for QUMOND]" if r["coupling"] == "QUMOND" else ""))
        P(f"   R: {r['R']}")
        gi = r["G2_interval"]
        P(f"   G2 frozen estimator [total-mass, corrected]: [{gi['canonical'][0]:.4f}, {gi['canonical'][1]:.4f}] / [{gi['alt'][0]:.4f}, {gi['alt'][1]:.4f}] vs band -> {r['G2']}")
        for f in FOOT:
            rd = r["read"][f]; g = r["gamma_ara5"][f][0]
            dl = (g - GH[f][0]) / GH[f][1]; dc = (g - CLEAN[f][0]) / CLEAN[f][1]
            ap = (1.10 <= g <= 1.15) and (0.01 <= rd["pooled_excess"] <= 0.04)
            P(f"   POST HOC [{f:9s}] gamma_v (ARA5 pipeline, 4 real.) {g:.4f} (spread {r['gamma_ara5'][f][1]:.4f}): {dl:+.2f} total sigma from gamma-hat {GH[f][0]}; {dc:+.2f} sigma from the cleanest third {CLEAN[f][0]}")
            P(f"      r_b " + " ".join(f"{v:+.3f}" for v in rd["rb"]) + f"  pooled excess {rd['pooled_excess']:+.4f}; ARA5 chi2_0 {rd['chi2_0']:.1f}, c {rd['c']:.3f}, chi2_c {rd['chi2_c']:.1f}")
            P(f"      D1 cleanest third {rd['ex_t1']:+.4f} (z {rd['z_t1']:+.2f}), its lowest-acc third {rd['ex_cell']:+.4f} (z {rd['z_cell']:+.2f}); low-minus-high mass {rd['dmass']:+.4f}")
            P(f"      (a') D2: gamma in 1.10-1.15 and pooled excess in +0.01..+0.04 -> {'REPORTED under (a'') POST HOC' if ap else 'not reported'}; "
              f"(b) gamma-1 <= 0.01 -> {'REPORTED under (b) POST HOC' if g - 1 <= 0.01 else 'not reported'}")
            P(f"      against the registered DR4 label (UNDECIDED; screened excluded only at gamma-hat >= {LAB[f][0]}, law-first only at <= {LAB[f][1]}): "
              f"{'not excluded' if LAB[f][1] < GH[f][0] < LAB[f][0] else 'excluded'} (gamma-hat {GH[f][0]} crosses neither line)")
    P(f"\nruntime {time.time() - t0:.0f} s")
    json.dump(rows, open(os.path.join(HERE, f"ara7_kernel_only{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    open(os.path.join(HERE, f"ara7_kernel_only{TAG}.out"), "w").write("\n".join(EN.OUTP) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

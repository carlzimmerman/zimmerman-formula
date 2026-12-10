#!/usr/bin/env python3
"""MUT2 controls: every committed grader reproduced before any search.
Run: python3 -u mut2_selftest.py
"""
import os, sys, math, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
import mut2_charge as CH
import mut2_screen as SC

P = M.M1.P
OK = {}
def chk(name, ok, msg):
    OK[name] = bool(ok); P(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")

t0 = time.time()
P("MUT2 controls; kappa = 1/2 and 5.41 FITTED; footings never pooled; no network")

# ---- G10c key control (the SPARC reference is the FAINT subset's median, MECH_SYNTH's control)
hud, sp = M._G10.setdefault("rows", M._g10c_rows())
Qh = M.M1.harness("g10c")
_faint = set(y["name"] for y in Qh.faint)
for lev, ref in (("L1", (1.673, 2.588)), ("L2", (0.158, 0.218))):
    qh = float(np.median([x["g_" + lev] / M.A0["canonical"] / 0.015 for x in hud]))
    qsp = float(np.median([x["g_" + lev] / M.A0["canonical"] / 0.015 for x in sp if x["name"] in _faint]))
    tolsp = 0.02 if lev == "L1" else 0.20   # L2's committed 0.218 is BPL1's 0.92-median approximation;
    # the exact q table gives 0.2434 (MECH_SYNTH's own control reads the same and is labelled unclean)
    chk(f"K0_g10c_key_{lev}", abs(qh / ref[0] - 1) <= 0.01 and abs(qsp / ref[1] - 1) <= tolsp,
        f"HUD q_E {qh:.4f} (ref {ref[0]}), SPARC-faint q_E {qsp:.4f} (ref {ref[1]}; L2's reference is the "
        f"0.92-median approximation, the exact table gives 0.2434)" if lev == "L2" else
        f"HUD q_E {qh:.4f} (ref {ref[0]}), SPARC-faint q_E {qsp:.4f} (ref {ref[1]}); tide = 2 g R^2/R_L^3")
# ---- G10c with the WRONG tide (TWOKEY / MECH_SYNTH), for the honesty test
for lev in ("L1", "L2"):
    for x in hud + sp:
        x["T_bug_" + lev] = 2.0 * x["gself"] / x["R_" + lev]
qh = float(np.median([x["T_bug_L1"] for x in hud])); qs = float(np.median([x["T_bug_L1"] for x in sp]))
P(f"  [info] TWOKEY/MECH_SYNTH tide at L1: T_HUD {qh:.3e}, T_SPARC {qs:.3e}; correct T_HUD {np.median([x['T_L1'] for x in hud]):.3e}, T_SPARC {np.median([x['T_L1'] for x in sp]):.3e}")

# ---- form B and MUT1's winning member
for f in M.FOOT:
    r = M.FORM_B; res = M.evaluate(r, f, stop_iv=False)
    chk(f"K0_formB_{f}", res["stage"] == "card" and tuple(res["tally"]) == (10, 5, 2, 0),
        f"{res['stage']} {res.get('tally')}")
    res = M.evaluate(M.MUT1_WIN, f, stop_iv=False)
    chk(f"K0_mut1win_{f}", res["stage"] == "card" and tuple(res["tally"]) == (11, 4, 2, 0),
        f"{res['stage']} {res.get('tally')} G2 {res.get('row', {}).get('G2')}")
    r = M.evaluate(M.AQUAL, f, stop_iv=False)
    chk(f"K0_AQUAL_{f}", r["stage"] in ("iv", "card") and all(r["row"][k] == "FAILS" for k in ("G0b" if False else "G1", "G3", "G14") if k in r["row"]) if r["stage"] == "card" else (r["stage"] == "iv" and "G14 FAILS" in r["why"]),
        f"{r['stage']} {r.get('why')}")

# ---- charge at A = 0
g0 = M.member(X="env", scr=M.single(M.factor("B", "step", L=25 * M.PC)),
              chg=dict(family="GA", w=0.2, rs=0.6, rc=3.0, A=0.0),
              charge=dict(sector="one_modulus", profile="env"))
REF11 = {"canonical": 319.0076962026908, "alt": 316.8995892535}
zn = M.M1.zn4_cells()
for f in M.FOOT:
    cc = M.M1.charge_card(g0, f)
    dz = max(abs(cc["Z"][hk] - zn[hk]["G-OUT-M3"]["Z"]) for hk in zn)
    chk(f"K0_charge_{f}", dz <= 0.01 and abs(cc["g11_B1"]["chi2"] / REF11[f] - 1) <= 1e-6,
        f"A=0 Z " + " / ".join(f"{cc['Z'][hk]:+.3f}" for hk in zn) + f"; B1 chi2 {cc['g11_B1']['chi2']:.6f} (ref {REF11[f]:.6f})")

# ---- the Yukawa ESD at beta^2 -> 0 (must reproduce the A = 0 baseline)
gY = M.member(scr=M.single(M.factor("B", "step", L=25 * M.PC)),
              charge=dict(sector="chameleon", profile="yukawa", beta=0.0, m=1.0, rho_c=1e-21, p_s=1/3))
cc = CH.yukawa_card(gY, "canonical", M.A0["canonical"])
chk("K0_yukawa_beta0", (not cc.get("error")) and all(abs(z - zn[hk]["G-OUT-M3"]["Z"]) <= 0.02 for hk, z in cc["Z"].items()),
    f"beta^2=0: Z " + " / ".join(f"{z:+.3f}" for z in cc["Z"].values()) + f", G11 chi2 {cc.get('g11_B1', {}).get('chi2')}")

# ---- a Yukawa at beta^2 = 1 for scale (no word)
gY2 = M.member(scr=M.single(M.factor("B", "step", L=25 * M.PC)),
               charge=dict(sector="chameleon", profile="yukawa", beta=1.0, m=1.0, rho_c=1e-24, p_s=1/3))
cc2 = CH.yukawa_card(gY2, "canonical", M.A0["canonical"])
P(f"  [info] Yukawa beta^2 1, m 1/Mpc, eps_gal {cc2['eps_gal']:.3g}, eps_cl {cc2['eps_cl']:.3g}: "
  f"Z " + " / ".join(f"{z:+.3f}" for z in cc2["Z"].values()) + f"; G11 groups " +
  ", ".join(f"{k} {v:+.2f}" for k, v in cc2["g11_B1"]["nsig"].items()) + f"; feasible {cc2['feasible']}")

# ---- TWOKEY honesty: its best 2-D object re-graded with its own and the correct tide
tw = dict(un=-33.45, vn=-2.65, wu=0.4, wv=0.2)
gT = M.member(scr=M.single(M.fac2("qnotch", "qcos", **tw)))
for lev, xa in (("L1", "T_L1"), ("L2", "T_L2")):
    # (a) TWOKEY's own tide
    def S_tw(rows):
        u = np.log10(np.array([x["T_bug_" + lev] for x in rows]))
        v = np.log10(np.array([x["g_" + lev] for x in rows]) / M.A0["canonical"])
        return np.clip(SC.f2("qnotch", u, v, tw)[0], 0, 1)
    Sh, Ss = S_tw(hud), S_tw(sp)
    Q = M.M1.harness("g10c")
    fi = [i for i, x in enumerate(sp) if x["name"] in set(y["name"] for y in Q.faint)]
    gi = [i for i, x in enumerate(sp) if x["name"] in set(y["name"] for y in Q.gasrich)]
    w = M.g10c_words(Sh, Ss, hud, sp, fi, gi)
    # (b) the correct tide (MUT2's G10c)
    wc = M.g10c_grade(gT, "canonical", M.A0["canonical"], lev, True)
    P(f"  [info] TWOKEY qnotch at {lev}: own tide {w['n_words']}/5 (hud {w['hud_med']:+.3f}, rms {w['rms']:.4f}) | "
      f"correct tide {wc['n_words']}/5 (hud {wc['hud_med']:+.3f}, rms {wc['rms']:.4f})")

P(f"\nfailed controls: {[k for k, v in OK.items() if not v]}; wall {time.time()-t0:.0f} s")
json.dump(OK, open(os.path.join(HERE, "selftest.json"), "w"), indent=1)
sys.exit(1 if any(not v for v in OK.values()) else 0)

#!/usr/bin/env python3
"""DR4CS1 gates G-twin-N and G-twin-B (criteria section 5), on mock shell populations only (no shell data exist).

16 shell population mocks (cs1_shell_popmocks, seeds 20261203200 + j); from each draw three catalogues of 18,000 pairs:
  H0      Newton + noise + perspective                          -> G-twin-N (both footings)
  T_can   the declared shape at gamma_inf = 1.1375, canonical a0  -> G-twin-B canonical
  T_alt   the declared shape at gamma_inf = 1.1575, alt a0        -> G-twin-B alt
Each catalogue goes through the full chain as S7 / S8 would treat it: x = the harness's frozen fit (fast mode, seed 20261204200 + j)
and DP8's weighted r_b; per-pair predictions from the catalogue's non-velocity columns and its stars' errors (cs1_mocks, R = 64,
seeds 20261203000 + k: H0 f = 1.0 / 1.3 and T_f); the section 2 rule (cs1_score.score_r) with sigma_sys fixed at the 250 pc
seed-mean (b) 0.0412 canonical / 0.0300 alt and at 0.020 for (b').
Pass marks (section 5; counting per DEPARTURES D-CS1-11 / 12):
  G-twin-N: REPLICATED in at most 1 of 16 and FAULT in at most 1 of 16 (recipe (b), recipe (b') and the combined word each);
  G-twin-B: mean over twins of (x - T'_f) within 1 mean sigma_fit, and NOT REPLICATED in at most 1 of 16 (each recipe and combined).
r_b words are printed as information (sigma_sys 0 for r_b: no 250 pc r_b ladder value is fixed by the criteria).
Checkpointed per catalogue in scratch (a restart resumes).  python3 -B cs1_twins.py [--n 16] [--nproc 4]
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_harness as H  # noqa: E402
import cs1_mocks as M  # noqa: E402
import cs1_shell_popmocks as S  # noqa: E402
import cs1_score as SC  # noqa: E402
FOOTS = M.FOOTS
SYS_FIXED = {"canonical": {"b": 0.0412, "b'": 0.020}, "alt": {"b": 0.0300, "b'": 0.020}}
XFIT_SEED0 = 20261204200
PARTS = os.path.join(H.SCR, "twins_parts_sel")
KINDS = ("H0", "T_canonical", "T_alt")
RPP = [M.R_DEFAULT]          # per-pair realisations inside each twin (criteria R = 64; --R to change, DEPARTURES D-CS1-26)
SELECT = [True]              # mock skies conditioned on the builder's cuts (D-CS1-25); --literal = DR4NZ1-style


def one_catalogue(j, kind, T, nproc):
    part = os.path.join(PARTS, f"twin_{j:02d}_{kind}.json")
    if os.path.exists(part):
        return json.load(open(part))
    hyp = "H0_f1.0" if kind == "H0" else kind
    ob = S.observe(T, hyp)
    s, gN, vt = S.cat_arrays(ob["cat"])
    foots = FOOTS if kind == "H0" else (kind.split("_", 1)[1],)
    frng = np.random.default_rng(XFIT_SEED0 + j)
    x = {f: H.gamma_fit(gN, vt, f, frng)[:2] for f in foots}
    rb = H.rb_stat(s, vt)
    c = {k: v for k, v in ob["cat"].items() if k != "v_perp_kms"}               # the predictions see no velocity
    hyps = ["H0_f1.0", "H0_f1.3"] + (["T_canonical", "T_alt"] if kind == "H0" else [kind])
    agg, _ = M.run(c, ob["star"], {"R": np.ones(len(s), bool)}, hyps, R=RPP[0], nproc=nproc, rungs=False, log=lambda *_: None,
                   select=SELECT[0], fit_foots=foots)
    zw = M.plx_z_width(ob["star"])
    out = {"j": j, "kind": kind, "n": int(len(s)), "z_width": zw, "x": x, "rb": dict(wmean=rb["wmean"], werr=rb["werr"]), "words": {}}
    for f in foots:
        pr = M.derived(agg["R"], f, zw)
        wg = SC.score_r(x[f][0], x[f][1], pr, SYS_FIXED[f]["b"], SYS_FIXED[f]["b'"], "gamma", RPP[0])
        wr = SC.score_r(rb["wmean"], rb["werr"], pr, 0.0, 0.0, "rb", RPP[0])
        out["words"][f] = dict(pred={k: pr[k] for k in ("gamma_N", "gamma_N_sd", "T_prime", "T_prime_sd", "sigma_noise_gamma", "rb_N", "rb_N_sd",
                                                       "rb_T", "rb_T_sd", "sigma_noise_rb")},
                               gamma={"b": wg["recipes"]["b"]["word"], "b'": wg["recipes"]["b'"]["word"], "combined": wg["word"],
                                      "z_N_b": wg["recipes"]["b"]["z_N"], "z_T_b": wg["recipes"]["b"]["z_T"],
                                      "z_N_bp": wg["recipes"]["b'"]["z_N"], "z_T_bp": wg["recipes"]["b'"]["z_T"]},
                               rb={"word_sys0": wr["word"], "z_N": wr["recipes"]["b"]["z_N"], "z_T": wr["recipes"]["b"]["z_T"]})
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), indent=1, default=float); os.replace(tmp, part)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=16); ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--R", type=int, default=M.R_DEFAULT); ap.add_argument("--literal", action="store_true")
    a = ap.parse_args()
    global PARTS
    RPP[0] = a.R; SELECT[0] = not a.literal
    PARTS = os.path.join(H.SCR, ("twins_parts_literal" if a.literal else "twins_parts_sel") + f"_R{a.R}")
    tag = ("_literal" if a.literal else "") + ("" if a.R == M.R_DEFAULT else f"_R{a.R}")
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()
    lines = []
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("DR4CS1 twins G-twin-N / G-twin-B on MOCK shell populations (no shell star exists or is read). " + H.HDR)
    P(f"  {a.n} draws x (H0, T_can, T_alt) catalogues of {S.N_TARGET:,d} pairs; per-pair predictions R = {a.R} each, mock skies "
      f"{'NOT conditioned (DR4NZ1-style, literal)' if a.literal else 'conditioned on the builder cuts 3-6, 9, 15 (D-CS1-25)'}; sigma_sys fixed "
      f"(b) {SYS_FIXED['canonical']['b']} / {SYS_FIXED['alt']['b']}, (b') 0.020")
    H.models(); H.dp8_model()
    res = {k: [] for k in KINDS}
    for j in range(a.n):
        T = None
        for kind in KINDS:
            part = os.path.join(PARTS, f"twin_{j:02d}_{kind}.json")
            if T is None and not os.path.exists(part):
                T = S.shell_draw(S.N_DRAW, np.random.default_rng(S.TWIN_SEED0 + j))
            r = one_catalogue(j, kind, T, a.nproc)
            res[kind].append(r)
        P(f"  twin {j + 1:2d}/{a.n} done ({time.time() - t0:.0f} s): H0 x can {res['H0'][-1]['x']['canonical'][0]:.4f} "
          f"(gamma_N {res['H0'][-1]['words']['canonical']['pred']['gamma_N']:.4f}) -> {res['H0'][-1]['words']['canonical']['gamma']['combined']}; "
          f"alt {res['H0'][-1]['x']['alt'][0]:.4f} -> {res['H0'][-1]['words']['alt']['gamma']['combined']}; "
          f"T_can x {res['T_canonical'][-1]['x']['canonical'][0]:.4f} (T' {res['T_canonical'][-1]['words']['canonical']['pred']['T_prime']:.4f}) -> "
          f"{res['T_canonical'][-1]['words']['canonical']['gamma']['combined']}; T_alt x {res['T_alt'][-1]['x']['alt'][0]:.4f} "
          f"(T' {res['T_alt'][-1]['words']['alt']['pred']['T_prime']:.4f}) -> {res['T_alt'][-1]['words']['alt']['gamma']['combined']}")
    gates = {}
    P("\nGATES (section 5)")
    for f in FOOTS:
        HN = res["H0"]; HB = res[f"T_{f}"]
        cnt = lambda rows, w, key: sum(1 for r in rows if r["words"][f]["gamma"][key] == w)
        cN = {key: dict(REPLICATED=cnt(HN, SC.REPL, key), FAULT=cnt(HN, SC.FAULTW, key), GUARD=cnt(HN, SC.GUARDW, key),
                        NOT_REPLICATED=cnt(HN, SC.NREPL, key)) for key in ("b", "b'", "combined")}
        passN = all(v["REPLICATED"] <= 1 and v["FAULT"] <= 1 for v in cN.values())
        dx = np.array([r["x"][f][0] - r["words"][f]["pred"]["T_prime"] for r in HB])
        sfm = float(np.mean([r["x"][f][1] for r in HB]))
        cB = {key: dict(NOT_REPLICATED=cnt(HB, SC.NREPL, key), REPLICATED=cnt(HB, SC.REPL, key), UNDECIDED=sum(1 for r in HB if r["words"][f]["gamma"][key].startswith("UNDECIDED")),
                        FAULT=cnt(HB, SC.FAULTW, key), GUARD=cnt(HB, SC.GUARDW, key)) for key in ("b", "b'", "combined")}
        passB_mean = bool(abs(dx.mean()) < sfm)
        passB = passB_mean and all(v["NOT_REPLICATED"] <= 1 for v in cB.values())
        rbN = {w: sum(1 for r in HN if r["words"][f]["rb"]["word_sys0"] == w) for w in (SC.REPL, SC.NREPL, SC.FAULTW, SC.UND)}
        rbB = {w: sum(1 for r in HB if r["words"][f]["rb"]["word_sys0"] == w) for w in (SC.REPL, SC.NREPL, SC.FAULTW, SC.UND)}
        xN = np.array([r["x"][f][0] for r in HN]); gNm = np.array([r["words"][f]["pred"]["gamma_N"] for r in HN])
        gates[f] = dict(G_twin_N_pass=bool(passN), G_twin_B_pass=bool(passB), twin_N_counts=cN, twin_B_counts=cB,
                        twin_B_mean_x_minus_Tprime=float(dx.mean()), twin_B_sd_x_minus_Tprime=float(dx.std(ddof=1)), twin_B_mean_sigma_fit=sfm,
                        twin_B_mean_ok=passB_mean, twin_N_mean_x_minus_gammaN=float((xN - gNm).mean()), twin_N_sd=float((xN - gNm).std(ddof=1)),
                        rb_information_sys0={"H0": rbN, "T": rbB})
        P(f"  [{f}] G-twin-N: " + "; ".join(f"({k}) REPLICATED {v['REPLICATED']}, FAULT {v['FAULT']}, NOT REPLICATED {v['NOT_REPLICATED']}, guard {v['GUARD']}"
                                          for k, v in cN.items()) + f" -> {'PASS' if passN else 'FAIL'}")
        P(f"        mean x - gamma_N over the H0 twins {(xN - gNm).mean():+.4f} (SD {(xN - gNm).std(ddof=1):.4f})")
        P(f"  [{f}] G-twin-B: mean (x - T'_f) {dx.mean():+.4f} (SD {dx.std(ddof=1):.4f}) vs mean sigma_fit {sfm:.4f} -> {'ok' if passB_mean else 'FAIL'}; " +
          "; ".join(f"({k}) NOT REPLICATED {v['NOT_REPLICATED']}, REPLICATED {v['REPLICATED']}, UNDECIDED {v['UNDECIDED']}" for k, v in cB.items()) +
          f" -> {'PASS' if passB else 'FAIL'}")
        P(f"  [{f}] r_b words, information (sigma_sys 0): H0 twins {rbN}; T twins {rbB}")
    out = dict(n=a.n, R_per_pair=a.R, selection_conditioned=not a.literal, sys_fixed=SYS_FIXED, gates=gates, twins=res, seeds=dict(draw=f"{S.TWIN_SEED0} + j", x_fit=f"{XFIT_SEED0} + j",
                                                                                 per_pair=f"{M.SEED0} + k"), wall_s=time.time() - t0)
    P(f"\nG-twin-N canonical {'PASS' if gates['canonical']['G_twin_N_pass'] else 'FAIL'}, alt {'PASS' if gates['alt']['G_twin_N_pass'] else 'FAIL'}; "
      f"G-twin-B canonical {'PASS' if gates['canonical']['G_twin_B_pass'] else 'FAIL'}, alt {'PASS' if gates['alt']['G_twin_B_pass'] else 'FAIL'}. "
      f"MOCK twins; wall {time.time() - t0:.0f} s. " + H.HDR)
    json.dump(out, open(os.path.join(HERE, f"cs1_twins{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"cs1_twins{tag}.out"), "w").write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

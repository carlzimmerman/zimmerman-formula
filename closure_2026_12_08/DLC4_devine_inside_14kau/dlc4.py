#!/usr/bin/env python3
"""DLC4 (FROZEN_CRITERIA.md, committed alone first): Devine's DR4 Tier 1 pairs cut to 2-14 kAU through our frozen
estimator, with the model population's upper separation limit set to 14 kAU (the only change). DLC2's standalone path
(dlc2.py, imported: it sha-checks the pipeline and the catalogue). Planted lines from EBM1's generator (ebm1.py, sha-checked).

  nice -n 15 python3 -I -B dlc4.py                 -> dlc4.json, dlc4.out
  DLC4_MUTATE=1 nice -n 15 python3 -I -B dlc4.py   -> dlc4_MUTATE.json (real C14 v-tilde x planted boost)

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
C08 = HERE.parent
EBM1 = C08 / "EBM1_estimator_bias_planted_mocks" / "ebm1.py"
EBM1_SHA = "13c2ac782714cc3f1a61702086de4e73259c1d1824c8853f363145b0c5f527ee"
if hashlib.sha256(EBM1.read_bytes()).hexdigest() != EBM1_SHA: raise SystemExit("ebm1.py sha256 differs")
sp = importlib.util.spec_from_file_location("dlc2", str(C08 / "DLC2_devine_short_pairs" / "dlc2.py"))
D2 = importlib.util.module_from_spec(sp); sp.loader.exec_module(D2)       # sha checks pipeline + catalogue
sp = importlib.util.spec_from_file_location("ebm1", str(EBM1))
E1 = importlib.util.module_from_spec(sp); sp.loader.exec_module(E1)
P = D2.P
MUTATE = os.environ.get("DLC4_MUTATE") == "1"
SEED, NMASTER, SMAX = 20261218, 3_000_000, 14.0
MOCK_SEEDS = [4401, 4402, 4403]
TRUTH = {"canonical": "B_can", "alt": "B_alt"}
D1REF = D2.D1                                    # DLC1 D1: 1.1700 / 1.1625
out_lines = []
def say(s): print(s, flush=True); out_lines.append(s)


def mock_row(mk):
    s = mk["s_au"] / 1e3; mt = mk["M1"] + mk["M2"]
    m = (s > 2.0) & (s < SMAX) & (mt > 0.464) & (mt < 4.31)
    gN = P.G * mt[m] * P.MSUN / (s[m] * P.KAU) ** 2
    return gN, mk["vt"][m]


def word(g, s, LN, LB, k1):
    if not k1: return "CANNOT TELL"
    if abs(g - LN) <= 2 * s and (LB - g) > 2 * s: return "WIDEST BIN CARRIES THE READING"
    if abs(g - LB) <= 2 * s and (g - LN) > 2 * s: return "BOOST PRESENT INSIDE 14 kAU"
    return "CANNOT TELL"


def main():
    rng = np.random.default_rng(SEED)
    say(f"DLC4 {'MUTATE (real C14 v-tilde x planted boost)' if MUTATE else ''}; pipeline, catalogue, ebm1 sha OK; seed {SEED}")
    m14 = P.make_population(NMASTER, rng, dr4=True, smin_kAU=2.0, smax_kAU=SMAX)    # model with smax 14 (the change)
    m30 = D2.master(rng, 2.0, 1, NMASTER)                          # frozen model (smin 2, smax 30)
    mW = P.make_population(NMASTER, rng, dr4=True, smin_kAU=SMAX, smax_kAU=30.0)    # info row W only
    say(f"model masters: smax14 {len(m14['s_obs'])} selected (max s {m14['s_obs'].max() / P.KAU:.3f} kAU); "
        f"frozen {len(m30['s_obs'])}; W (14-30) {len(mW['s_obs'])}")
    mod = {f: {"14": P.model_medians(m14, D2.A0[f], P.GRID, rng), "30": P.model_medians(m30, D2.A0[f], P.GRID, rng),
               "W": P.model_medians(mW, D2.A0[f], P.GRID, rng)} for f in D2.A0}
    H = D2.his_rows()
    sel = {"C14": H["base"] & (H["sep"] > 2) & (H["sep"] < SMAX), "D1": H["base"] & (H["sep"] > 2) & (H["sep"] < 30),
           "W": H["base"] & (H["sep"] >= SMAX) & (H["sep"] < 30)}
    say("rows: " + ", ".join(f"{k} {int(v.sum())}" for k, v in sel.items()))
    NC = int(sel["C14"].sum())
    R = {"rows_n": {k: int(v.sum()) for k, v in sel.items()}, "fits": {}, "mocks": {}, "lines": {}, "K1": {},
         "controls": {}, "words": {}, "lean_ints": {}, "mutate": MUTATE}
    # planted mocks (EBM1 generator, f_h = 0), same three seeds for every truth
    mocks = {t: [mock_row(E1.make_mock(P, sd, t, 0.0)) for sd in MOCK_SEEDS] for t in ("N", "B_can", "B_alt")}
    for f in D2.A0:
        a0 = D2.A0[f]
        vt_c = H["vt"][sel["C14"]].copy()
        if MUTATE:
            gNc = H["gN"][sel["C14"]]
            vt_c = vt_c * P.gamma_of_y(gNc / a0, E1.PLANT[TRUTH[f]], P.y_extN(a0))
        R["fits"][f] = {"C14": D2.fit(H["gN"][sel["C14"]], vt_c, mod[f]["14"], a0, rng),
                        "D1": D2.fit(H["gN"][sel["D1"]], H["vt"][sel["D1"]], mod[f]["30"], a0, rng),
                        "W": D2.fit(H["gN"][sel["W"]], H["vt"][sel["W"]], mod[f]["W"], a0, rng)}
        for row in ("C14", "D1", "W"):
            x = R["fits"][f][row]
            say(f"  [{f:9s}] {row:4s} N {x['n']:5d}  gamma-hat {x['g']:.4f} +- {x['s']:.4f}  kappa {x['kappa']:.4f}  bins {x['bins']}  counts {x['counts']}")
        # lines (full mocks) and K1 injection gate (subsamples of C14's N)
        R["mocks"][f] = {}; R["K1"][f] = {}
        for lab, t in (("N", "N"), ("B", TRUTH[f])):
            full, sub = [], []
            for i, (gN, vt) in enumerate(mocks[t]):
                full.append(D2.fit(gN, vt, mod[f]["14"], a0, rng))
                k = rng.permutation(len(vt))[:NC]
                sub.append(D2.fit(gN[k], vt[k], mod[f]["14"], a0, rng))
            gs = np.array([x["g"] for x in full]); gsub = np.array([x["g"] for x in sub])
            R["mocks"][f][lab] = {"truth": E1.PLANT[t], "full": full, "sub": sub}
            R["lines"][f + "_" + lab] = {"mean": float(gs.mean()), "se": float(gs.std(ddof=1) / np.sqrt(3))}
            sig = float(np.mean([x["s"] for x in sub])); tol = max(2 * sig, 0.02)
            R["K1"][f][lab] = {"recovered_mean": float(gsub.mean()), "sigma": sig, "tol": tol,
                               "ok": bool(abs(gsub.mean() - E1.PLANT[t]) <= tol)}
            say(f"  [{f:9s}] line {lab} (truth {E1.PLANT[t]:.4f}): full mocks N {[x['n'] for x in full]} g {list(np.round(gs, 4))} "
                f"mean {gs.mean():.4f} se {R['lines'][f + '_' + lab]['se']:.4f}; at C14's N {NC}: {list(np.round(gsub, 4))} "
                f"mean {gsub.mean():.4f}, sigma {sig:.4f}, tol {tol:.4f} -> {'PASS' if R['K1'][f][lab]['ok'] else 'FAIL'}")
        c = R["fits"][f]["C14"]; d1 = R["fits"][f]["D1"]
        LN, LB = R["lines"][f + "_N"]["mean"], R["lines"][f + "_B"]["mean"]
        sep_ok = (LB - LN) > 2 * c["s"]
        k1 = R["K1"][f]["N"]["ok"] and R["K1"][f]["B"]["ok"] and sep_ok
        k0 = abs(d1["g"] - D1REF[f][0]) <= d1["s"]
        R["controls"][f] = dict(K0=bool(k0), K0_diff=d1["g"] - D1REF[f][0], K1_recover_N=R["K1"][f]["N"]["ok"],
                                K1_recover_B=R["K1"][f]["B"]["ok"], K1_separable=bool(sep_ok), LB_minus_LN=LB - LN,
                                two_s=2 * c["s"], K1=bool(k1), K2_kappa_in_window=c["kappa_in_window"])
        R["words"][f] = word(c["g"], c["s"], LN, LB, k1) if (k0 and c["n"] >= 1000) else "NOT EVALUABLE"
        R["lean_ints"][f] = {"g": round(c["g"] * 1e4), "s": round(c["s"] * 1e4), "LN": round(LN * 1e4),
                             "LB": round(LB * 1e4), "k1": bool(k1), "k0": bool(k0 and c["n"] >= 1000)}
        say(f"  [{f:9s}] K0 {'PASS' if k0 else 'FAIL'} (D1 {d1['g']:.4f} vs {D1REF[f][0]:.4f})  "
            f"K1 recover N {'PASS' if R['K1'][f]['N']['ok'] else 'FAIL'} B {'PASS' if R['K1'][f]['B']['ok'] else 'FAIL'}  "
            f"separable L_B-L_N {LB - LN:.4f} vs 2s {2 * c['s']:.4f} {'PASS' if sep_ok else 'FAIL'}  "
            f"K2 kappa {'inside' if c['kappa_in_window'] else 'OUTSIDE (SYSTEMATIC-LIMITED)'}  -> WORD {R['words'][f]}")
    name = "dlc4_MUTATE" if MUTATE else "dlc4"
    json.dump(R, open(HERE / f"{name}.json", "w"), indent=1)
    open(HERE / f"{name}.out", "w").write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()

"""SKA1 Parts A and B (before any dispersion): in-sample check with blind flags, and out-of-sample predictions.
Inputs (committed beside this script): blind_flags.json {name: {"T": 0/1, "ref": ...}}, partB_structure.jsonl.
Run: python3 -I -B ska1_predict.py   -> ska1_predict.out, predictions.json.   Criteria FROZEN_CRITERIA.md.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
SK1 = os.path.join(CL, "SKM1_sweep_key_mutation_search", "skm1.py")
src = open(SK1).read(); ns = {"__file__": SK1, "__name__": "skm1_lib"}
exec(compile(src[:src.index("R = dict(lane=")], "skm1_prefix", "exec"), ns)
SK2 = os.path.join(CL, "SKM2_sweep_key_tides_environment", "skm2.py")
src2 = open(SK2).read(); ns2 = {"__file__": SK2, "__name__": "skm2_lib"}
exec(compile(src2[:src2.index("\nR = dict(lane=")], "skm2_prefix", "exec"), ns2)
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
GPAR_C = 0.005
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)


BF = json.load(open(os.path.join(HERE, "blind_flags.json")))
PB = [json.loads(l) for l in open(os.path.join(HERE, "partB_structure.jsonl")) if l.strip()]
CHK = {}
P("SKA1 predictions (no dispersion read).  K* = tidal AND gpar > 0.005")
# K2 recipe
a0 = ns["A0"]["canonical"]; gN = 0.3 * a0
k2a = abs(nu(gN / a0) * gN / (0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))) - 1)
ge = 1e4 * a0; k2b = abs(nu((gN + ge) / a0) / (1 + 1 / ((gN + ge) / a0)) - 1)
CHK["K2"] = k2a < 1e-12 and k2b < 0.01
P(f"[K2] {'PASS' if CHK['K2'] else 'FAIL'}  isolated law {k2a:.1e}; strong field -> Newton (nu - 1 ~ a0/g_e) {k2b:.1e}")
words = {}; preds = {}
for f, a0 in ns["A0"].items():
    S = ns["systems"](f, a0)
    # K1: SKM2's own flags reproduce its survivors
    L = np.array([[math.log10(s["A"]), math.log10(s["B"]), math.log10(s["C"])] for s in S]); LX = np.einsum("kj,ij->ki", ns2["E"], L)
    lab = np.array([s["lab"] for s in S]); sw, kp = lab == "SWEEP", lab == "KEEP"
    T0 = np.array([s["name"] in ns2["T_IMAGING"] for s in S])
    m0 = ns2["fam_margins"](LX, sw, kp, T0, {})["F2"]
    ref = json.load(open(os.path.join(CL, "SKM2_sweep_key_tides_environment", "skm2.json")))["footings"][f]["imaging"]["F2"]
    CHK[f"K1_{f}"] = int((m0 > 0).sum()) == ref["n"] and abs(float(m0.max()) - ref["top"][0][1]) < 1e-12
    P(f"[K1_{f}] {'PASS' if CHK[f'K1_{f}'] else 'FAIL'}  SKM2 flags -> {int((m0 > 0).sum())} survivors (SKM2 {ref['n']}), top margin {m0.max():.6f}")
    # Part A
    missing = [s["name"] for s in S if s["lab"] != "NONE" and s["name"] not in BF]
    Tb = np.array([int(BF.get(s["name"], {}).get("T", 0)) == 1 for s in S])
    gp = np.array([s["A"] * s["C"] / s["B"] for s in S])
    swept_pred = Tb & (gp > GPAR_C)
    okA = bool(np.all(swept_pred[sw]) and not np.any(swept_pred[kp]))
    changed = [s["name"] for s, a, b in zip(S, T0, Tb) if a != b and s["lab"] != "NONE"]
    P(f"  [{f}] Part A: blind flags missing for {len(missing)} labelled systems {missing[:6]}")
    P(f"  [{f}] Part A: flags changed vs SKM2 (labelled systems): {changed}")
    P(f"  [{f}] Part A: SWEEP predicted swept: {[s['name'] for s, x in zip(S, swept_pred) if x and s['lab'] == 'SWEEP']}; "
      f"KEEP wrongly swept: {[s['name'] for s, x in zip(S, swept_pred) if x and s['lab'] == 'KEEP']}; "
      f"SWEEP not swept: {[s['name'] for s, x in zip(S, swept_pred) if (not x) and s['lab'] == 'SWEEP']}")
    words[f] = "IN-SAMPLE HOLDS" if okA else "IN-SAMPLE FAILS"
    P(f"  [{f}] PART A WORD: {words[f]}")
    # Part B predictions
    pl = []
    for s in PB:
        need = [s.get("stellar_mass_Msun"), s.get("Re_kpc"), s.get("d_host_kpc")]
        if any(v in (None, "", "null") for v in need) or (s.get("host_Vc_kms") in (None, "", "null") and s.get("host_mass_Msun") in (None, "", "null")):
            P(f"  [{f}] {s['name']:22s} EXCLUDED: a required field is missing (criteria Part B)"); continue
        M = float(s["stellar_mass_Msun"]); r = 4 / 3 * float(s["Re_kpc"]) * KPC; d = float(s["d_host_kpc"]) * KPC
        Vh = s.get("host_Vc_kms")
        if Vh in (None, "", "null"):
            Mh = float(s["host_mass_Msun"]); Vh = (G * Mh * MS * a0) ** 0.25 / 1e3; vsrc = "law speed of host mass"
        else:
            Vh = float(Vh); vsrc = "given"
        gN = G * M * MS / r ** 2; ge = (Vh * 1e3) ** 2 / d
        gpar = G * M * MS / (r * (Vh * 1e3) ** 2)
        T = int(BF.get(s["name"], {}).get("T", 0))
        st = "SWEPT" if (T == 1 and gpar > GPAR_C) else "KEPT"
        sN = math.sqrt(r * gN / 3) / 1e3; sB = math.sqrt(r * nu((gN + ge) / a0) * gN / 3) / 1e3
        pl.append(dict(name=s["name"], host=s.get("host"), T=T, gpar=gpar, key=st, sigma_swept=sN, sigma_kept=sB, Vh=Vh, Vh_src=vsrc,
                       d_kind=s.get("d_kind"), sigma_ref=s.get("sigma_ref")))
        P(f"  [{f}] {s['name']:22s} T {T} gpar {gpar:.2e} -> {st:5s}  sigma_swept {sN:6.2f}  sigma_kept {sB:6.2f} km/s  (Vh {Vh:.0f}, {vsrc})")
    preds[f] = pl
ok = all(CHK.values())
P(f"\n  gates: {'ALL PASS' if ok else 'FAIL'}")
P("  These predictions are committed before any dispersion is fetched. kappa = 1/2 and 5.41 FITTED; adopts nothing.")
json.dump(dict(lane="SKA1", gpar_c=GPAR_C, checks=CHK, partA=words, predictions=preds), open(os.path.join(HERE, "predictions.json"), "w"), indent=1)
open(os.path.join(HERE, "ska1_predict.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)

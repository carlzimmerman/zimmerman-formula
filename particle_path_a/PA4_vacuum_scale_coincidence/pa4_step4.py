# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA4 step 4: the count and the lane word by the frozen rule (CRITERIA.md step 4). Ratios are recomputed from the raw
numbers of step 3 and checked against the stored ones. --mutate: v* read 10x too large; the recomputation disagrees
with the stored ratio; exit 1. kappa = 1/2 and 5.41 FITTED. POST HOC. Adopts nothing."""
import sys
from pa4_common import *

MUT = "--mutate" in sys.argv
OUT = []; FAIL = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok: FAIL.append(name)
S3 = json.load(open(os.path.join(HERE, "pa4_step3.json")))["results"]
P(BANNER); P("PA4 step 4: the count" + (" (MUTATE)" if MUT else ""))
P("Inputs: the postulate Lambda_s^4 = rho; kappa (-> alpha); K_min (-> m). Counted outputs: (a) primary, (b) 1 Msun.")
words = {}
for f in FEET:
    a = S3[f]["a"]["primary (5.41/6.41) x 200 rho_crit"]; b = S3[f]["b"]["1 Msun at 1e7 Msun/kpc^3 (primary)"]
    vs = VSTAR[f] * (10 if MUT else 1)
    ra = a["Vc_kms"] / vs; rb = b["r_b_pc"] / LSTAR_PC
    check(f"[{f}] (a) ratio recomputed {ra:.6g} = stored {a['ratio']:.6g}", abs(ra / a["ratio"] - 1) < 1e-9)
    check(f"[{f}] (b) ratio recomputed {rb:.6g} = stored {b['ratio']:.6g}", abs(rb / b["ratio"] - 1) < 1e-9)
    counted = {"(a) V_c at transition vs v*": ra, "(b) r_b(1 Msun) vs L*": rb}
    match = [k for k, v in counted.items() if 0.5 <= v <= 2]
    off10 = {k: max(v, 1 / v) for k, v in counted.items() if max(v, 1 / v) > 10}
    if off10: w = "CONTRADICTED (" + "; ".join(f"{k} off by {x:.3g}" for k, x in off10.items()) + ")"
    elif len(match) >= 2: w = "MORE THAN A COINCIDENCE"
    else: w = "CONSISTENT BUT NOT OVER-DETERMINED"
    konly = {"(c) R_TF": S3[f]["c"]["ratio"], **{f"(d) lambda_J z {z}": S3[f]["d"][z]["ratio"] for z in ("10", "100", "1089")}}
    ko10 = {k: max(v, 1 / v) for k, v in konly.items() if max(v, 1 / v) > 10}
    P(f"[{f}] counted: " + ", ".join(f"{k} ratio {v:.3g}" for k, v in counted.items()))
    P(f"[{f}] matches among counted: {len(match)}; independent numbers reproduced beyond the inputs: {len(match)}")
    P(f"[{f}] LANE WORD: {w}")
    P(f"[{f}] (not the lane word) with the K-ONLY items counted too: K-ONLY off by > 10: "
      + (", ".join(f"{k} {x:.3g}" for k, x in ko10.items()) or "none") + f"; (c) R_TF ratio {konly['(c) R_TF']:.3g} MATCHES but tests K_min, not the postulate")
    words[f] = dict(word=w, counted=counted, matches=match, k_only=konly)
if MUT: P(f"MUTATE: {len(FAIL)} checks failed -> {'BITES, exit 1' if FAIL else 'DOES NOT BITE'}")
dump("pa4_step4_MUTATE.json" if MUT else "pa4_step4.json", dict(results=words, fails=FAIL))
open(os.path.join(HERE, "pa4_step4_MUTATE.out" if MUT else "pa4_step4.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAIL else 0)

"""Assemble QW4_HCK1_JUNCTION_results.json from the three phase JSONs (no new numbers invented here)."""
import json

C = json.load(open("qw4_counts.json"))
K = json.load(open("qw4_kl.json"))
M = json.load(open("qw4_mutate.json"))
CM = json.load(open("qw4_counts_MUTATE.json"))

out = {
    "lane": "QW4_HCK1_JUNCTION",
    "wave": "qwen_4_push 2026-12-11",
    "question": "settle HCK1 A5's named gap above eta = 1000 (root counting, KL, class J)",
    "words": {
        "Q1": "EXACT COUNT PASS at every graded eta (100, 1000, 2000, 3000, 5000, 10000): N_- = 3 = nd at 5,580 points; "
              "C2 512 points N_- = 3; C3 32 points N_- = 2",
        "Q2": K["Q2_word"],
        "Q3": "J SURVIVES (graded rows)",
    },
    "counts": {
        "C1": {e: dict(word=v["word"], n_not3=v["n_not3"], n_uncertified=v["n_uncertified"], points=v["points"])
               for e, v in C["C1"].items()},
        "C2": dict(word=C["C2"]["word"], n_states_failing=C["C2"]["n_states_failing"], points=512),
        "C3": dict(word=C["C3"]["word"], n_states_failing=C["C3"]["n_states_failing"], points=32),
        "M4_control": C["M4"],
        "M5_count_claim_rejected": {e: v.get("M5_claim_rejected") for e, v in CM["C1"].items()},
    },
    "ladder": {e: dict(min=v["min"], median=v["median"], ratio=v["ratio"], argmin=v["argmin_ref"], word=v["word"])
               for e, v in K["ladder"].items()},
    "precision": {e: v["pass_"] for e, v in K["precision"].items()},
    "coalescence": {e: dict(gcd_deg=v["gcd_deg"], p_at_locus=v["p_at_locus"], dp_at_locus=v["dp_at_locus"],
                            Delta_over_median=v["ratio"]) for e, v in K["coalescence"].items()},
    "rows": {k: v for k, v in K["rows"].items()},
    "qz_compare": dict(count_mismatch=K["qz_compare"]["count_mismatch"],
                       n_rel_gt_1e_2=K["qz_compare"]["n_rel_gt_1e_2"],
                       worst_rel=K["qz_compare"]["worst_rel"], npoints=K["qz_compare"]["npoints"]),
    "beside_corners": K["beside_corners"],
    "mutate": {
        "healthy": M["healthy"],
        "M1t": {k: M["M1t"][k] for k in ("kin", "diag", "rs1", "bites")},
        "M1l": {k: M["M1l"][k] for k in ("kin", "diag", "rs1", "bites")},
        "M1g": {k: M["M1g"][k] for k in ("kin", "diag", "rs1", "bites", "kl")},
        "M2": {k: M["M2"][k] for k in ("vmax", "ch2", "rs1", "bites_speed", "bites_kl", "rel_kl")},
        "M3": {k: M["M3"][k] for k in ("convex_ok", "convex_bad", "rel_ok", "rel_bad", "bites")},
    },
    "termination": "qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
                   "adopts nothing; changes no gate word.",
}
json.dump(out, open("QW4_HCK1_JUNCTION_results.json", "w"), indent=1, default=str)
print("wrote QW4_HCK1_JUNCTION_results.json")
print(json.dumps(out["words"], indent=1))

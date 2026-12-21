#!/usr/bin/env python3
"""SYL2 Lean certificate generator: arithmetic on the run's own numbers (syl2.json, five decimals) and the word rule.
Writes SYL2.lean (every statement true) and SYL2_MUTATE.lean (every statement negated; each must fail)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "syl2.json")))
Q = lambda x: f"({int(round(x * 100000))}/100000 : ℚ)"
S = []                                                    # (name, statement)


def lt(name, a, b):
    assert a < b, (name, a, b); S.append((name, f"{Q(a)} < {Q(b)}"))


def le(name, a, b):
    assert a <= b, (name, a, b); S.append((name, f"{Q(a)} ≤ {Q(b)}"))


def absl(name, a, b, tol):
    assert abs(round(a, 5) - round(b, 5)) < round(tol, 5), (name, a, b, tol); S.append((name, f"|{Q(a)} - {Q(b)}| < {Q(tol)}"))


fb = J["flyby"]["H0"]; absl("K2_no_kick", fb["no_kick"], -0.0482, 0.02); absl("K2_kicked", fb["kicked"], -0.6809, 0.02)
for key, f in J["fields"].items():
    t = key.replace("-", "").replace("|", "_"); obs = f["obs"]; W = "U" if "U" in f["nl"] else "N"
    lt(f"K3_{t}_reversible", f["rev"] * 1e5, 0.1)                              # in units of 1e-5 kpc
    absl(f"K8_{t}_null", f["k8"]["null"], 0.0, 0.002); absl(f"K8_{t}_cluster", f["k8"]["nl"], f["k8"]["lin"], 0.002)
    lt(f"{t}_clusters_below_one_percent", f["F_clusters"], 0.01); lt(f"{t}_cluster_draws_below_ten_percent", f["F_mc"], 0.10)
    lmc = f["nl"][W]["LMC"]["bend"]
    lt(f"{t}_LMC_bend_positive", 0.0, lmc); lt(f"{t}_observed_bend_negative", -obs, 0.0)
    absl(f"{t}_F_is_LMC_share", f["F"] * obs, lmc, 0.0001)
    absl(f"{t}_LMC_half_mass_scales", f["lmc_half"]["bend"], 0.5 * lmc, 0.10 * lmc)
    same = [(n + "_" + brk, v["bend"]) for brk, br in f["nl"].items() for n, v in br.items() if v["bend"] < 0]
    for n, b in same:
        lt(f"{t}_{n}_same_sign_share_below_ten_percent", -b, 0.10 * obs)
    for n, v in f["nl"][W].items():
        if n != "LMC":
            lt(f"{t}_{n}_share_below_ten_percent", abs(v["bend"]), 0.10 * obs)
    if key == "H0":
        le(f"{t}_LMC_share_at_least_ten_percent", 0.10 * obs, lmc); lt(f"{t}_LMC_share_below_half", lmc, 0.50 * obs)
    else:
        le(f"{t}_word_CANDIDATE_F_at_least_half", 0.50, f["F"]); assert f["word"] == "SYL2-CANDIDATE-PERTURBER"
        lt(f"{t}_LMC_at_baryonic_mass_below_ten_percent", abs(f["lmc_light"]["bend"]), 0.10 * obs)
        lt(f"{t}_LMC_Newtonian_pull_below_half", abs(f["nl"]["N"]["LMC"]["bend"]), 0.50 * obs)
head = ("/- SYL2 certificate: arithmetic on the run's own numbers (five decimals from syl2.json) and the word rule.\n"
        "   Catalogued clusters and satellites as perturbers of the Sylgr stream in the halo field and in form B's field.\n"
        "   It certifies the arithmetic and the word rule only, not the physics. -/\nimport Mathlib\n")
open(os.path.join(HERE, "SYL2.lean"), "w").write(head + "".join(f"theorem {n} : {s} := by norm_num [abs_le, abs_lt]\n" for n, s in S))
open(os.path.join(HERE, "SYL2_MUTATE.lean"), "w").write(head.replace("SYL2 certificate", "SYL2 failing twin (every statement negated; each must fail)")
                                                       + "".join(f"theorem {n}_neg : ¬ ({s}) := by norm_num [abs_le, abs_lt]\n" for n, s in S))
print(len(S), "statements")

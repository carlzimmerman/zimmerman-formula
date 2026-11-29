"""DEX1 words (criteria sha256 5f73ad81...). Usage: python3 -I -B dex1_words.py DERIVE.json NUMBERS.json OUT.json"""
import sys, json
D = json.load(open(sys.argv[1])); N = json.load(open(sys.argv[2]))
ka = all(N[k]["ok"] for k in ("KA1", "KA2", "KA3", "KA4"))
assert ka, "known answers failed: no word printed"
words = {}
for f in ("canonical", "alt"):
    w = {}
    w["i"] = ("NOT CONSTRUCTIBLE (the explicit count step survives; a constant rho_DE does no work)"
              if D["form_i"]["explicit_step_survives"] else "RE-EXAMINE")
    w["iii"] = ("NOT CONSTRUCTIBLE (AC2q has no mu_K; on one shift-symmetric field the step survives and V(phi) is R541B's charge source)"
                if D["form_iii"]["explicit_step_survives"] else "RE-EXAMINE")
    # (ii-a)
    if not D["form_iia"]["conserved"]:
        w["iia"] = "NOT CONSTRUCTIBLE (conservation)"
    elif not N["K_STATIC_iia"][f]["PASS"]:
        w["iia"] = "EXISTS BUT BREAKS THE STATIC LAW"
    else:
        w["iia"] = "EXCHANGE TERM EXISTS (healthy, DESI-safe)"
    # (ii-b)  order K-STATIC, K-HEALTH, K-DESI ; K-EARLY structural (n = 0 => q = 0)
    b = N["iib_local"][f]
    if not D["form_iib"]["conserved"]:
        w["iib"] = "NOT CONSTRUCTIBLE (conservation)"
    elif not b["K_STATIC_PASS"]:
        w["iib"] = "EXISTS BUT BREAKS THE STATIC LAW"
    elif not b["K_HEALTH_PASS"]:
        w["iib"] = "EXISTS BUT DARK ENERGY CANNOT SUPPLY IT LOCALLY"
    elif not N["K_DESI"][f]["K_DESI_PASS"]:
        w["iib"] = "EXISTS BUT DESI-DISFAVOURED"
    else:
        w["iib"] = ("EXCHANGE TERM EXISTS (healthy, DESI-safe) for a rolling dark energy, 1 + w >= %.1e; "
                    "not for an exact cosmological constant" % b["one_plus_w_min_at_Rk_max"])
    words[f] = w
out = dict(mutate=D["mutate"], known_answers_pass=ka, words=words)
json.dump(out, open(sys.argv[3], "w"), indent=1)
print(json.dumps(out, indent=1))

"""LAW1: collect search / post / card into law1_main.json, with the fresh-process regrade of every carded member's five
words and the lane word per footing (FROZEN_CRITERIA section 4).  Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "law1_search.json"))); SM = json.load(open(os.path.join(HERE, "law1_search_MUTATE.json")))
PO = json.load(open(os.path.join(HERE, "law1_post.json"))); CA = json.load(open(os.path.join(HERE, "law1_card.json")))
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
def tally(row): return [sum(1 for g in ROWS if row[g] == t) for t in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED")]
def beats(t, ref): return t[0] > ref[0] and t[1] <= ref[1]

# fresh-process regrade of the carded members' five words
code = ("import json,law1_core as L,law1_search as LS\nP=json.load(open('law1_post.json'));o={}\n"
        "for f in L.FOOT:\n r=L.rows(f);X=LS.Xdict(r,f)\n for k,v in P[f]['per_key'].items():\n"
        "  if v: w,n=L.words(r,L.S_member(v['factors'],X));o[f+'|'+k]=dict(words=w,num=n)\nprint(json.dumps(o))")
fresh = json.loads(subprocess.run([sys.executable, "-B", "-c", code], cwd=HERE, capture_output=True, text=True, check=True).stdout)

out = dict(footings={})
for foot in ("canonical", "alt"):
    s = S[foot]; po = PO[foot]
    k0 = dict(formB=CA[f"{foot}|K0|form B"]["tally"], seed=CA[f"{foot}|K0|MUT1 11/4/2 seed"]["tally"],
              mutate_stage=CA[f"{foot}|MUTATE|form B a0x10"]["stage"], mutate_search_five=sum(v["n_five"] for v in SM[foot]["keys"].values())
              + SM[foot]["two_factor"]["n_five"] + SM[foot]["mutation"]["distinct_five"], K1=po["K1"]["PASS"])
    controls_ok = k0["formB"] == [10, 5, 2, 0] and k0["seed"] == [11, 4, 2, 0] and k0["mutate_stage"] == "i" and k0["mutate_search_five"] == 0 and k0["K1"]
    cards = {}
    for key, rep in po["per_key"].items():
        if rep is None: continue
        for sd in ("form B", "MUT1 11/4/2 seed"):
            c = CA[f"{foot}|{key}|{sd}"]; ref = CA[f"{foot}|K0|{sd}"]["row"]
            row = c["row"]; t = tally(row)
            # DIAGNOSTIC (DEPARTURES D6): the most generous reading - G7/G14 and the length rows (G12, G16) and G10a's
            # length part taken from the seed (as if the phantom played no part in the background and the class
            # lengths were the seed's inner lengths); health and every other row as frozen
            gen = dict(row)
            for g in ("G7", "G12", "G14", "G16"):
                if gen[g] == "NOT GRADED": gen[g] = ref[g]
            fw = fresh[f"{foot}|{key}"]["words"]
            if gen["G10"] == "NOT GRADED" and all(fw.values()) and c["post"]["sparc_S_dev"] <= 1e-3: gen["G10"] = "PASSES"
            cards[f"{key}|{sd}"] = dict(member=rep["member"], factors=rep["factors"], n_fit=rep["n_fit"], stage=c["stage"], why=c.get("why", ""),
                                        row=row, tally=t, beats_formB=beats(t, [10, 5, 2, 0]), beats_seed=beats(t, [11, 4, 2, 0]),
                                        diagnostic_generous_row=gen, diagnostic_generous_tally=tally(gen),
                                        health=rep["health"], holdout_word=rep["holdout"]["word"], agc114905=rep["holdout"].get("agc114905"),
                                        redteam_PASS=rep["redteam"]["PASS"], redteam=rep["redteam"], lensing=rep["lensing"],
                                        fresh_words=fw, S_X_at_gates=c["S_X_range_at_gate_points"], post=c.get("post"))
    healthy_cards = [v for v in cards.values() if v["stage"] == "card" and v["health"]["word"] == "HEALTHY"]
    best = max(healthy_cards, key=lambda v: (v["tally"][0], -v["tally"][1], -v["tally"][3])) if healthy_cards else None
    if not controls_ok: word = "NO VERDICT"
    elif any(v["tally"] == [17, 0, 0, 0] and v["redteam_PASS"] and v["holdout_word"] == "HOLD-OUT SURVIVOR" for v in healthy_cards): word = "PASSES ALL 17"
    elif any(v["beats_formB"] for v in healthy_cards): word = "BEATS FORM B"
    elif any(v["tally"] == [10, 5, 2, 0] for v in healthy_cards): word = "TIES"
    else: word = "NO MEMBER BEATS FORM B"
    out["footings"][foot] = dict(word=word, controls=k0, controls_ok=controls_ok,
                                 stage_b=dict(keys={k: dict(n_members=v["n_members"], n_five=v["n_five"], max_words=v["max_words"], best=v["best"]["member"])
                                                     for k, v in s["keys"].items()},
                                              two_factor=dict(n_pairs=s["two_factor"]["n_pairs"], n_five=s["two_factor"]["n_five"], best=s["two_factor"]["best"]["member"]),
                                              mutation=dict(distinct_five=s["mutation"]["distinct_five"], best=s["mutation"]["best"]["member"]),
                                              Kg_diagnostic=s.get("Kg_diagnostic"), baseline_words=s["baseline"]["n_words"]),
                                 health_words=po["health_words"], cards=cards,
                                 best_healthy=None if best is None else dict(member=best["member"], tally=best["tally"]))
json.dump(out, open(os.path.join(HERE, "law1_main.json"), "w"), indent=1, default=float)
for f, v in out["footings"].items():
    print(f"[{f}] WORD {v['word']}; controls ok {v['controls_ok']} {v['controls']}")
    for k, c in v["cards"].items():
        print(f"   {k}: {c['member']} stage {c['stage']} tally {c['tally']} (generous diag {c['diagnostic_generous_tally']}); health {c['health']['word']}; "
              f"hold-out {c['holdout_word']}; red team {'PASS' if c['redteam_PASS'] else 'FAIL'}")

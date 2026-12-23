"""OLR1 step 5: scores and words of the touched lanes, by their own programs, on the old light, on plain places (no rule) and on places that pass the rule. Reads the trees _external_data/olr1/{old,plain,new} only.
python3 -B olr1_table.py -> olr1_table.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled"""
import json, os, re, numpy as np; ME = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(ME)), "_external_data", "olr1"); T = ("old", "plain", "new"); OUT = []
def say(s=""): print(s); OUT.append(s)
P = lambda t, f: os.path.join(X, t, "closure_2026_12_22", f); J = lambda t, f: json.load(open(P(t, f)))
def flat(x, p=""):
    if isinstance(x, dict): return {q: v for k, y in x.items() for q, v in flat(y, p + "|" + str(k)).items()}
    if isinstance(x, list): return {q: v for k, y in enumerate(x) for q, v in flat(y, p + "|" + str(k)).items()}
    return {p: float(x)} if isinstance(x, (int, float)) and not isinstance(x, bool) else {}
say("How far the stored scores S of light move (errors): plain places against the old random points (check b, line 0.5), and the repair against plain places")
LANES = {"CLF5 main row and rows": ("CLF5_lone_galaxies_weigh_the_clock/clf5_real.json", lambda k: "|light|" in k), "KWH1, weakest row by stiffness": ("KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json", lambda k: k.startswith("|light|")), "KWH2, theta 0.5, weakest and main row, each sky and both": ("KWH2_light_on_a_second_sky/kwh2_light_real.json", lambda k: k.startswith("|S|") and "|0.5|" in k and k.endswith(("|weakest", "|main"))), "OPR11, weakest row": ("OPR11_two_more_clocks/opr11_light_real.json", lambda k: k.startswith("|light|")), "FCP1, weakest row": ("FCP1_fixed_cost_push/fcp1_light_real.json", lambda k: k.startswith(("|light|", "|filled|")))}
for lab, (f, u) in LANES.items():
    a = [flat(J(t, f)) for t in T]; k = [q for q in a[0] if u(q) and all(q in b for b in a)]
    if not k: say(f"{lab}: no such keys"); continue
    v = np.array([[b[q] for q in k] for b in a]); d1, d2 = v[1] - v[0], v[2] - v[1]; i = np.abs(d1).argmax(); say(f"  {lab}: {len(k)} scores; plain less old: mean {d1.mean():+.2f}, spread {d1.std():.2f}, largest {d1[i]:+.2f} at {k[i]}; over 0.5: {(np.abs(d1) > .5).sum()}; repaired less plain: mean {d2.mean():+.2f}, spread {d2.std():.2f}; repaired less old: mean {(v[2] - v[0]).mean():+.2f}")
say(); say("Words")
def lines(lab, f, pat):
    r = {t: [l.strip() for l in open(P(t, f)) if re.search(pat, l)] for t in T}; say(f"-- {lab}")
    for i in range(max(len(r[t]) for t in T)):
        for t in T: say(f"   {t:5s} {r[t][i][:260] if i < len(r[t]) else '(none)'}")
lines("CLF5, both programs (tree plain: the second still on its own old light; its plain scores are in second_program/s_words.out)", "CLF5_lone_galaxies_weigh_the_clock/clf5_joint.out", r"main program:|LANE:"); lines("CLF5's mass term", "CLF5_lone_galaxies_weigh_the_clock/clf5_real.out", "TERM IS TOO LIGHT"); lines("KWH1", "KWH1_whole_halo_of_the_soft_clock/kwh1_joint.out", "^WORD"); lines("KWH2's sum, no vote", "KWH2_light_on_a_second_sky/kwh2_sum.out", r"^(canonical|alt): "); lines("KWH2, power", "KWH2_light_on_a_second_sky/kwh2_light_power.out", r"\(e\) power"); lines("KWH3's sum, light to R500 (the closing page's later count)", "KWH3_clusters_by_light/kwh3_shared.out", r"common error 0.2, shared by [01].0"); lines("OPR11", "OPR11_two_more_clocks/opr11_joint.out", r"^WORD|ONLY STRAINED \(least|y0 0.08: light|y0 0.13: light"); lines("OPR11's blind program, own curve", "OPR11_two_more_clocks/blind/b_together.out", "own curve|main rows alone:"); lines("FCP1", "FCP1_fixed_cost_push/fcp1_joint.out", "^WORD|together .* everything"); lines("ROOM", "CKP1_clock_five_ways/ROOM/room_joint.out", "WORD"); lines("LGL1", "LGL1_light_round_the_loneliest/lgl1_real.out", "WORD|D = halos|second word"); lines("WFI17, WFI19 are in olr1_wide17.out and olr1_wide19.out; KWH1B, weakest rows", "KWH1B_blind_whole_halo/kwh1b_light.out", "WEAKEST"); lines("OPR12", "OPR12_what_the_clock_verdicts_assume/opr12_score.out", "RESTS|LEANS|NOT REST")
say("-- OPR9 (its program stops after printing: its sums typed in by hand are of the old light)")
for t, f in (("old", os.path.join(os.path.dirname(os.path.dirname(ME)), "closure_2026_12_22", "OPR9_one_clock_joint", "opr9_joint.out")), ("new", os.path.join(X, "run", "new_OPR9_o_opr9_joint.py.log"))):
    for l in open(f):
        if re.search("WORD|CLF5 alone, light|usual score, all|^FAIL sums", l): say(f"   {t:5s} {l.strip()[:260]}")
say("OLR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(ME, "olr1_table.out"), "w").write("\n".join(OUT) + "\n")

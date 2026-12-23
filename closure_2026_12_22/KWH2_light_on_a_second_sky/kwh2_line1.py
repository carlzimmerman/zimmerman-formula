"""KWH2, after the fact, no vote: what the closing page's line 1 would read in each simulated sky of lone pairs if the light of both skies stood in place of KiDS's light. The scoring of light and pairs is LHL1's (lhl1_pairs.py, unchanged: added in squares, theta 0.5, least over 2 to 16 per Mpc), the floor of the one-stiffness clock is TNG1's table (KTP1's own grade), the rule is the closing page's program.
  python3 -W ignore -B kwh2_line1.py      -> kwh2_line1.out, .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP_ = os.path.dirname(ME); sys.argv = ["x"]; sys.path[:0] = [UP_ + "/LHL1_lost_halos_in_the_pairs", UP_ + "/CLR1_closing_rule"]
import lhl1_pairs as Q, clr1_rule as CR; J = json.load(open(ME + "/kwh2_light_real.json")); TN = json.load(open(UP_ + "/TNG1_second_gas_simulation/tng1_words.json")); WD = json.load(open(UP_ + "/CLR1_closing_rule/words.json")); FT = ("canonical", "alt"); MU7 = (2., 3.5, 5., 6.3, 8., 10., 16.); AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); G = []
def say(s=""): print(s, flush=True); G.append(s)
w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"
SKY = (("the sky as it was, t 0", "one", 0., "beside: the sky as it was"), ("DESI's crowds, t 0.49", "main", .49, "beside: DESI's heavy ones in crowds"), ("TNG300, stripped ones directly", "main", None, "stripped ones, directly (t_d)"), ("TNG300, main reading", "main", None, "TNG300's t"), ("Simba", "main", 1.56, "Simba's t"), ("none of the lost ones in the sky", "none", 0., "beside: none of them in the sky"))
L = Q.load(); KIDS = {f: list(L["KL"][f]["0.5"]) for f in FT}; pick = lambda f, m: J["S"]["both"][f][f"{m:g}|0.5"] if f"{m:g}|0.5" in J["S"]["both"][f] else None; BOTH = {f: [pick(f, m)["weakest"] if pick(f, m) else J["beyond"]["both"][f][f"{m:g}|0.5"] for m in MU7] for f in FT}; O = {}
say("light alone, theta 0.5, weakest row, by 2 3.5 5 6.3 8 10 16 per Mpc"); [say(f"  {f}: KiDS " + " ".join(f"{x:.2f}" for x in KIDS[f]) + " | both skies " + " ".join(f"{x:.2f}" for x in BOTH[f])) for f in FT]
say("\nlight and lone pairs together, least over the stiffnesses (where); the word of the soft clock; line 1 of the closing page, with the floor by KTP1's own grade and by LHL1's way"); bad = 0
for n, q, t, key in SKY:
    t = TN["canonical|" + key]["t"] if t is None else t; S = {}
    for tag, src in (("KiDS", KIDS), ("both", BOTH)):
        for f in FT: L["KL"][f]["0.5"] = list(src[f])
        S[tag] = Q.score(q, round(t, 4), AL)
    for f in FT:
        T = TN[f"{f}|{key}"]; a, m = Q.least(S["KiDS"], f, "kwh", "T"); b, mb = Q.least(S["both"], f, "kwh", "T"); bad += abs(a - T["W1"]) > .02; l = lambda x, y: CR.closing(dict(WD[f], KWH1=w1(x), KTP1=w2(y)))[0]; pr = {c[1]: v["S"] for (g, c), v in S["both"]["o"].items() if g == f and c[0] == "kwh"}
        O[f"{f}|{n}"] = dict(t=t, kids=a, both=b, at=mb, line=l(b, T["W2"]), line_indirect=l(b, T["W2_indirect"]), before=l(a, T["W2"]), pairs={f"{k:g}": v for k, v in pr.items()}); say(f"  {n}, t {t:.2f}, {f}: KiDS {a:.2f} ({m:g}) {w1(a)} [printed {T['W1']:.2f}], line 1 {l(a, T['W2'])} | both skies {b:.2f} ({mb:g}) {w1(b)}, line 1 {l(b, T['W2'])}; {l(b, T['W2_indirect'])} | pairs alone at 3.5 5 6.3 8 10: " + " ".join(f"{pr[x]:.2f}" for x in (3.5, 5., 6.3, 8., 10.)))
say(("PASS" if not bad else "FAIL") + " with KiDS's light the printed scores of LHL1, LHL2 and TNG1 come back within 0.02"); json.dump(O, open(ME + "/kwh2_line1.json", "w"), indent=0)
say("KWH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/kwh2_line1.out", "w").write("\n".join(G) + "\n")

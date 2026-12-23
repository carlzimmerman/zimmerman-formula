"""TNG1B, second part: word B after the mend (amendments A1, A2 of TNG1). Joins the scores W1 (tng1b_score.py) and W2 (tng1b_floor.py), asks clr1_rule.py for line 1, applies the page's rule.
  python3 -W ignore -B tng1b_words2.py      -> tng1b_words2.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); B = os.path.join(os.path.dirname(UP), "_external_data", "tng1_blind"); sys.argv = ["x"]; sys.path.insert(0, UP + "/CLR1_closing_rule")
import clr1_rule as CR
J = lambda n: json.load(open(n)); R, W1, W2, I = J(B + "/mend_real.json")["word"], *[{**J(B + f"/mend_rows_{x}.json"), **J(B + f"/free_rows_{x}.json")} for x in ("W1", "W2")], J(B + "/mend_rows_in.json") + J(B + "/free_rows_in.json"); WD = J(UP + "/CLR1_closing_rule/words.json"); K1, K2 = J(B + "/known_W1.json"), J(B + "/known_W2.json"); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"; K0 = {"canonical": 5.87, "alt": 6.07}; line = lambda f, a, b: CR.closing(dict(WD[f], KWH1=w1(a), KTP1=w2(b)))[0]
k = "as it is, weight 0.8784"; P(f"known answers: sky as it is, weight 0.8784: W1 {K1[k]['canonical']['W1']:.2f} / {K1[k]['alt']['W1']:.2f} (3.46 / 4.11), W2 {K2[k]['canonical']['W2']:.2f} / {K2[k]['alt']['W2']:.2f} (ktp1_mended.out prints 5.87 / 6.06)"); P(f"word A: {R['A']} [AFTER A MEND]; mark THE REAL SKY IS SLOWER: {R['mark']}; mark RESOLUTION: {R['res']}; check (d) passed: {R['d_ok']}")
for f in ("canonical", "alt"):
    P(f"\n{f}"); L = {}
    for n, q, t, *_ in I:
        a, b = W1[n][f]["W1"], W2[n][f]["W2"]; L[n] = line(f, a, b); P(f"   {n:42s} t {t:5.2f} q {q:4s}: W1 {a:.2f} {w1(a)}, W2 {b:.2f} {w2(b)} ({W2[n][f]['row']}); {L[n]}")
        if n == "(11) Simba's 1.56": a, b = W1["t"][f]["W1"], K0[f] + W1["t"][f]["raw2"] - W1["as it is"][f]["raw2"]; m = "(12) W2 by LHL1's indirect way"; L[m] = line(f, a, b); P(f"   {m:42s} t {R['t']:5.2f} q main: W1 {a:.2f} {w1(a)}, W2 {b:.2f} {w2(b)}; {L[m]}")
    three = {L[n] for n in ("t", "t less its error", "t and its error")}; other = [n for n in L if n[0] == "(" and L[n] != L["t"]]; w = "STILL OPEN" if len(three) > 1 else "HANGS ON " + "; ".join(other) if other else "SETTLED: " + L["t"]; mk = " [AFTER A MEND]" + (" [THE REAL SKY IS SLOWER]" if R["mark"] else "")
    P(f"WORD B {f}: " + (w + mk if R["d_ok"] else f"CANNOT TELL{mk}, because check (d) fails. Without that check it would be: {w}{mk}")); P(f"   voting rows with another line than the main one: {'; '.join(other) if other else 'none'}")
    P(f"   beside: W1 with clusters {W1['t'][f]['clusters']:.2f}; threshold clock at 0.08 and 0.13: {W1['t'][f]['own08']:.2f}, {W1['t'][f]['own13']:.2f}; stiffness 0 and 3.5, pairs alone: {W1['t'][f]['raw0']:.2f}, {W1['t'][f]['raw35']:.2f}")
P("\nspeeds of the simulated pairs by ring, km/s: " + "; ".join(f"{n} {[round(x) for x in W1[n]['canonical']['speeds']]}" for n in ("as it is", "t", "(3) t_d")))
P("TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1b_words2.out", "w").write("\n".join(LG) + "\n")

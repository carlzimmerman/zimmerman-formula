"""WGH2 step 3 (FROZEN_CRITERIA.md section 5): the two weights joined, and what the joined weight says. python3 -W ignore -B wgh2_words.py known | real -> wgh2_words_<mode>.out
known: WGH1's weight alone must give back the printed scores of KWH1 (closing page), KTP1 and OFC2. real: DECADE (wgh2_real.json) with KiDS, every row; then the closing word by clr1_rule.py.
The scorers are taken from their own lanes and run unchanged on their stored runs. For the row 'each galaxy its own mass' KiDS's own row for that model is used (the model is shared); every other row changes DECADE alone."""
import os, sys, json, math; sys.dont_write_bytecode = True; HD = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HD); mode = sys.argv[1]; Q = []; FT = ("canonical", "alt")
def P(s=""): print(s, flush=True); Q.append(s)
def head(path, cut):
    """the functions of another lane's program, without the part that prints and writes"""
    a = sys.argv; sys.argv = ["x"]; s = open(path).read(); assert s.count(cut) == 1, path; g = {"__file__": path, "__name__": "part"}; sys.path.insert(0, os.path.dirname(path)); exec(compile(s.split(cut)[0], path, "exec"), g); sys.argv = a; return g
C1 = head(UP + "/CLR1_closing_rule/clr1_weight.py", "own = [(al, er)"); O2 = head(UP + "/OFC2_one_clock_joint_count/ofc2_weight.py", "W = {\"all pairs"); np = O2["np"]
sys.path.insert(0, UP + "/KTP1_known_truth_pairs"); a_ = sys.argv; sys.argv = ["x"]; import ktp1_grade as K1; sys.argv = a_; sys.path.insert(0, UP + "/CLR1_closing_rule"); import clr1_rule as RU
G1 = open(UP + "/KTP1_known_truth_pairs/ktp1_grade.out").read(); K10 = "has no vote" not in G1.split("\n")[0]; RW = lambda f: [r for r in ("R1", "R2", "R3", "R4", "R5") + (("kick10",) if K10 else ()) if K1.have(r, f, 2)]
def soft(al, er):
    """KWH1's clock: least joint count of light and pairs, and with clusters; per footing (value, stiffness, theta)"""
    o = {}
    for f in FT:
        t = {(mu, th): (C1["LI"][f][f"{th:g}"][j], C1["pairs"](f, mu, th, [(al, er)]), C1["CL"][f, th][f"{mu:g}"]["C"]) for j, mu in enumerate(C1["MU"]) for th in C1["TH"]}; g = {k: math.hypot(v[0], v[1]) for k, v in t.items()}; h = {k: math.hypot(g[k], v[2]) for k, v in t.items()}; b, e = min(g, key=g.get), min(h, key=h.get); o[f] = (g[b], *b, h[e], *e)
    return o
def stiff(al, er): return {f: K1.rep(lambda r: K1.P(r, f, 2)[0], f, al, er, rows=RW(f))["use"] for f in FT}
Y = {}
def joint(al, er, NN=(1.0, 3.0)):
    """OFC2's X for n = 1 and 3"""
    T = O2["table"](al, er); o = {}
    for f in FT:
        for n in NN:
            if (f, n) not in Y: N = np.load(f"{UP}/OFC2_one_clock_joint_count/ofc2_model/null_{f}_{n:g}.npz"); A = np.array([O2["A_grid"](O2["CD"][k], O2["A0"][f], n)[0][:, 0] for k in O2["NAMES"]]); D = A - N["off"][0]; Y[f, n] = np.maximum(D.mean(0) / np.sqrt((N["sd"][0] ** 2).sum(0) / 144 + .04), 0) ** 2
            o[f, n] = math.sqrt((Y[f, n] + O2["read"](O2["H0"][f], O2["Z"][f"{f}|{n}|half"]) + O2["read"](T[f], O2["Z"][f"{f}|{n}|four"])).min())
    return o
w1 = lambda t: "OPEN AGAIN" if t < 3 else "ONLY STRAINED" if t < 5 else "STAYS SHUT"; w2 = lambda t: "FLOOR STANDS" if t >= 5 else "FLOOR LOWERED"
def closing(W1, W2):
    D = json.load(open(UP + "/CLR1_closing_rule/words.json")); return {f: RU.closing(dict(D[f], KWH1=W1[f], KTP1=W2[f])) for f in FT}
def line(lab, al, er, side=False):
    s, t = soft(al, er), stiff(al, er); W1, W2 = {f: w1(s[f][0]) for f in FT}, {f: w2(t[f]) for f in FT}; c = closing(W1, W2); P(f"{lab}: weight {al:.3f} +- {er:.3f}")
    for f in FT: P(f"    {f:9s} soft where held {s[f][0]:.2f} at {s[f][1]:g} per Mpc, theta {s[f][2]:g} {W1[f]} (with clusters {s[f][3]:.2f}); one stiffness, 2 per Mpc {t[f]:.2f} {W2[f]}; closing word: {c[f][0]}")
    if side: x = joint(al, er); P("    OFC2's joint count X, n = 1 / n = 3: " + "; ".join(f"{f} {x[f, 1.0]:.2f} / {x[f, 3.0]:.2f}" for f in FT))
    return dict(W1=W1, W2=W2, word={f: c[f][0] for f in FT}, soft={f: s[f][0] for f in FT}, stiff=t)
K = json.load(open(UP + "/WGH1_weighed_pairs/wgh1_real.json")); rec = lambda r: (max(r["recipes"][:3]) - min(r["recipes"][:3])) / 2; KA, KE, KR = K["all"]["alpha"], K["all"]["total"], rec(K["all"])
def join(a, e, r, b=(KA, KE, KR)):
    """inverse variance without the recipe part, which both share and which is added in full afterwards"""
    v = np.array([e ** 2 - r ** 2, b[1] ** 2 - b[2] ** 2]); w = 1 / v / (1 / v).sum(); return float(w @ [a, b[0]]), float(math.sqrt(1 / (1 / v).sum() + (w @ [r, b[2]]) ** 2)), float(abs(a - b[0]) / math.sqrt(v.sum())), float(w[0])
if mode == "known": r = line("WGH1's weight alone", .876, .127, True); P("to come back: soft 3.36 / 4.09, with clusters 5.35 / 5.61 (clr1_weight.out); one stiffness 5.54 / 5.73 (ktp1_grade.out); X 6.61 / 6.05 and 7.23 / 6.39 (ofc2_weight.out); closing words as on the page: CLOSED AS FAR AS THE DATA GO, twice")
else:
    J = json.load(open(HD + "/wgh2_real.json")); KID = json.load(open(HD + "/wgh2_kids.json")); q = lambda n: (J[n]["alpha"], J[n]["total"], J[n]["recipe"]); d = q("all"); al, er, far, w = join(*d); P(f"KiDS {KA:.3f} +- {KE:.3f}; DECADE {d[0]:.3f} +- {d[1]:.3f}; {far:.2f} joint errors apart{' -> NOT EVALUABLE' if far > 3 else ''}; joined {al:.3f} +- {er:.3f} (DECADE carries {w * 100:.0f} per cent)"); P(); M = line("JOINED, main", al, er, True); O = {"main": dict(M, weight=[al, er])}; P(); P("rows that may turn a word"); fr = set()
    R = {n: join(*q(n)) for n in ("two far source bins", "sources behind z + 0.3", "no extra-source step", "box redshifts")}; o = K["the replay's recipe"]; R["each galaxy its own mass"] = join(*q("each galaxy its own mass"), (o["alpha"], o["total"], rec(o))); R["KiDS weight of WGH1's blind program, 0.852 +- 0.112"] = join(*d, (.852, .112, KR)); R["KiDS weight with 200 random points per member"] = join(*d, (KID["alpha"], math.hypot(KID["stat"], K["all"]["syst"]), KR))
    for n, (a, e, _, _) in R.items():
        r = O[n] = dict(line("  " + n, a, e), weight=[a, e])
        for f in FT:
            for k, lab in (("W1", "soft"), ("W2", "one stiffness"), ("word", "closing word")):
                if r[k][f] != M[k][f]: fr.add(f"{f}, {lab}: {r[k][f]} ({n})")
    P(); P("for information"); O["DECADE alone"] = line("  DECADE alone", d[0], d[1], True)
    P(); P("FRAGILE: " + ("no row turns a word" if not fr else "; ".join(sorted(fr)))); lw = {f: M["word"][f] for f in FT}; same = {f: "CLOSED AS FAR AS THE DATA GO" for f in FT}; P("LANE WORD (before the blind program): " + ("NOT EVALUABLE" if far > 3 else "THE CLOSING WORD STAYS" if lw == same else "; ".join(f"{f}: {lw[f]}" for f in FT)) + (" [FRAGILE]" if fr else "")); json.dump(O, open(HD + "/wgh2_words.json", "w"), indent=0)
P("WGH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(f"{HD}/wgh2_words_{mode}.out", "w").write("\n".join(Q) + "\n")

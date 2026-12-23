"""Review of TNG1, scores. The lane's scorer (LHL1) is used on purpose; the points, the averaging of views and the error treatment are mine.
  OMP_NUM_THREADS=1 python3 -W ignore -B review_scores.py   -> review_scores.out"""
import os, sys, json; ME = os.path.dirname(os.path.abspath(__file__)); LN = os.path.dirname(ME); UP = os.path.dirname(LN); sys.dont_write_bytecode = True; sys.argv = ["x"]; sys.path[:0] = [UP + "/LHL1_lost_halos_in_the_pairs"]; import numpy as np, lhl1_pairs as Q
AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); FT = ("canonical", "alt"); O = []; CL = [c for c in Q.CL[1:] if c[0] == "kwh"]
def say(s): O.append(s); print(s, flush=True)
two = lambda s: " / ".join(f"{Q.least(s, f, 'kwh', 'T')[0]:.2f}" for f in FT)
say("1. two voting rows at once: more (or fewer) lost galaxies AND a lower speed. Soft clock, light and pairs, canonical / alt; line 3")
for q, t in (("one", 1.27), ("main", .37), ("one", .11), ("one", .37), ("one", .47), ("one", .54), ("one", .71), ("one", .85), ("main", 1.07)): say(f"   q {q:4s} t {t:4.2f}: {two(Q.score(q, t, AL, clocks=CL))}")
J = json.load(open(LN + "/tng1_pairs.json")); tng, um1 = np.array(J["tng"]), np.array(J["um"]["one|0"]); jk = np.array(J["rooms"]); C = 26 / 27 * (jk - jk.mean(0)).T @ (jk - jk.mean(0)); L = Q.load(); S = L["S"]; main = list(Q.WS.DR)[0]; Z0 = L["Z"]; at0 = Q.at
av = np.exp(np.mean([np.log(S[main, k]["one|0"]) for k in Q.WS.SD if k], 0)); say(f"2. TNG300's own pairs as the sky. UM's ring speeds: one set of views, used by the lane {np.round(um1, 1).tolist()}; mean over the scorer's views {np.round(av, 1).tolist()}; so the sky the lane put in is on average {np.round(tng / um1 * av, 1).tolist()}, not TNG300's {np.round(tng, 1).tolist()}")
D0 = Z0["D"]; say(f"   errors of ln speed by ring: in the score {np.round(D0[0, 1, 1], 3).tolist()} (and 0.05 added in squares); TNG300's own {np.round(np.sqrt(np.diag(C)), 3).tolist()}, which the lane's score leaves out")
def sky(r, q, t, add=0., al=AL, how="ratio"):
    """how 'ratio': UM's speeds of each view times exp(r) (the lane's way); 'flat': TNG300's ring speeds (times exp(r)) in every view, the other data rows by their own ratio to the main row"""
    D = D0.copy(); D[:, :, 1] = np.sqrt(D[:, :, 1] ** 2 + add); L["Z"] = dict(D=D, p=Z0["p"]); own = {id(S[n, k]): (n, k) for n in Q.WS.DR for k in Q.WS.SD}
    def put(d, a, b): n, k = own[id(d)]; return np.array(at0(d, "one", 0.)) * np.exp(r) if how == "ratio" else tng * np.exp(r) * np.array(at0(d, "one", 0.)) / np.array(at0(S[main, k], "one", 0.))
    Q.at = put; s = Q.score(q, t, al, clocks=CL); Q.at = at0; L["Z"] = Z0; return s
r1, z0 = np.log(tng / um1), np.zeros(4); d = np.diag(C); ALT = lambda x: tuple((n, a / x, e / x) for n, a, e in AL)
for q, t in (("one", 0.), ("main", .54), ("main", 1.32)):
    say(f"   slowing from UM (q {q}, t {t:g}): the lane's way {two(sky(r1, q, t))}; TNG300's own ring speeds in every view {two(sky(z0, q, t, how='flat'))}; that, with TNG300's own error in the score {two(sky(z0, q, t, d, how='flat'))}")
rng = np.random.default_rng(11); z = np.array([[Q.least(s, f, "kwh", "T")[0] for f in FT] for s in (sky(r, "main", .54, how="flat") for r in rng.multivariate_normal(z0, C, 60))]); say(f"   60 draws as the lane does, with TNG300's own ring speeds in every view (t 0.54): 16, 50, 84 per cent {np.round(np.percentile(z[:, 0], [16, 50, 84]), 2).tolist()} / {np.round(np.percentile(z[:, 1], [16, 50, 84]), 2).tolist()}, below 3 in {(z < 3).mean(0).round(2).tolist()}")
say("   weight of the real halos over the sky's, 0.8821 for UM; if TNG300's halos are x times UM's at equal stars the weight against TNG300 is 0.8821 / x (t 0.54, TNG300's error in): " + "; ".join(f"x {x}: {two(sky(z0, 'main', .54, d, ALT(x), 'flat'))}" for x in (.8, .9, 1., 1.1, 1.25)))
for t in (.54, 1.32): x = Q.score("main", t, AL, clocks=CL); say(f"3. the soft clock by stiffness per Mpc, UM's sky at t {t}: " + "; ".join(f"{c[1]:g}: " + " / ".join(f"{x['o'][f, c]['T']:.2f}" for f in FT) for c in CL))
open(ME + "/review_scores.out", "w").write("\n".join(O) + "\n")
for q, t in (("half", 1.59), ("main", 1.65), ("none", 0.)): x = Q.score(q, t, AL, clocks=CL); say(f"   the same, q {q} t {t}: " + "; ".join(f"{c[1]:g}: " + " / ".join(f"{x['o'][f, c]['T']:.2f}" for f in FT) for c in CL))
open(ME + "/review_scores.out", "w").write("\n".join(O) + "\n")

#!/usr/bin/env python3
"""Which words can gate G12 still reach under Carl's rule of 2026-12-21 (b), given the votes that are already published?
Best case for form B, per footing: today's published votes stand, and future published DR4 data follow form B exactly
(a whole curve that could have failed, plus one radius at 20 kpc and one at 50 kpc). Uses g12_rule.py unedited.
Information only: moves no word. kappa = 1/2, 5.41, L* FITTED; footings never pooled."""
import json, os, time
import numpy as np
import g12_rule as G
t0 = time.time(); LOG, BAD = [], []
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): say(f"  {'PASS' if ok else 'FAIL'}  {n}"); BAD.extend([] if ok else [n])
SW = os.path.join(G.C.HERE, "..", "SWP1_every_paper_since_gaia_dr4"); PUB = G.published()
BRO = [json.load(open(os.path.join(SW, f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
R = np.arange(6., 27.5, 1.); ERR, COM = .02, .005      # a good future curve: 2 % per point, 0.5 % common (3 % / 1 % on this grid could not have failed on alt, so it would not vote)
def ideal(f):
    c = G.plant(G.S.curve("RMv", f, R)[100], R, ERR, COM, "future curve = form B")
    mid = lambda q: float(np.mean(G.S.band("RMv", f, q)[:2]))
    s = dict(id="future radii = form B", R0_kpc=8.122, gaia_release="DR4", published="2027-06-01", ref="planted", g12=dict(ours=False, correlation=None),
             scalars={q: dict(value=mid(q), sigma_stat=1., sigma_sys=0.) for q in ("P2_V20", "P5_V50")}); s["g12"]["common errors"] = False
    return [c, s]
def who(A, f): return sorted({(r, x[0]) for r, v in G.word(A, f)[1].items() for x in v if x[1] == "against"})
say("Gate G12: the words still open, best case for form B. Information only; the card moves only by Carl's decision.\n")
O = {}
for f, own in (("canonical", "Monari"), ("alt", "Brooks")):
    A = PUB + BRO; F = ideal(f); drop = [a for a in A if not a["id"].startswith(own)]
    o = O[f] = {"today": G.word(A, f)[0], "votes against today": who(A, f), "future data = form B, today's votes stand": G.word(A + F, f)[0], "the same, no published votes": G.word(F, f)[0],
                f"the same, {own} et al. withdrawn": G.word(drop + F, f)[0], "votes against without them": who(drop, f)}
    say(f"[{f}]  (the planted curve could have failed: lowest gap for a predicted halo {G.could_fail(F[0], f):+.1f}, line -9; at 3 % and 1 %: {G.could_fail(G.plant(G.S.curve('RMv', f, R)[100], R, .03, .01, 'x'), f):+.1f})"); [say(f"    {k:<46} {v}") for k, v in o.items()]
say("\n== checks ==")
check("today: NOT DECIDED on canonical, FAILS on alt (as swp1_g12_rule.out)", O["canonical"]["today"] == "NOT DECIDED" and O["alt"]["today"] == "FAILS")
check("form B's own future data pass the gate when nothing else is published, so the test can pass", all(O[f]["the same, no published votes"] == "PASSES" for f in O))
for f, own in (("canonical", "Monari"), ("alt", "Brooks")):
    check(f"[{f}] with today's votes the best word left is NOT DECIDED", O[f]["future data = form B, today's votes stand"] == "NOT DECIDED")
    check(f"[{f}] the only votes against are {own} et al.'s; without them the gate could pass", all(x[1].startswith(own) for x in O[f]["votes against today"]) and O[f][f"the same, {own} et al. withdrawn"] == "PASSES")
say("\nSo while these votes stand G12 cannot turn into a PASS on either footing. Reachable maximum, each footing:")
say("  adopted rules: nine passes + G15 + G16 = 11/17; present theory: nine passes + G15 = 10/17.")
O["failed checks"] = BAD; say(f"\nfailed checks: {BAD or 'none'}; {time.time() - t0:.0f} s")
json.dump(O, open(os.path.join(G.C.HERE, "g12_reach.json"), "w"), indent=1); open(os.path.join(G.C.HERE, "g12_reach.out"), "w").write("\n".join(LOG) + "\n")

#!/usr/bin/env python3
"""ENV3, why the two programs differ on section 6. Written after both had reported, by the one reader allowed to open both; gives no word.
The main program lets 0.034 to 0.040 fewer galaxies through the rule than the sky does (inside the line of 0.05); the blind one 0.002 to 0.016 more. A stricter rule makes a lonelier list.
Here the main program's made list takes in as many more lenses as the sky's share asks for. w = 1: they stand in the places of an average lens that fails; w = 0: in those of one that passes.
nice -n 10 python3 -B env3_compare.py -> env3_compare.out    Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; TITLE = __doc__.split("\n")[0]
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); src = open(os.path.join(HERE, "env3_rule.py")).read(); src = src[:src.index("R, pr, M = rule(")].replace('Out("env3_rule")', 'Out("env3_compare")'); exec(compile(src, "env3_rule.py", "exec"))
import numpy as np
CH = json.load(open(os.path.join(HERE, "env3_check.json"))); p, real = np.array(CH["pas"]), np.array(CH["real"]); M = made(Q); own = lambda s: M[s, "own"][0] + M[s, "star"][0]; sur = lambda s: M[s, "sur"][0]; L = [TITLE]
R0, _, _ = rule(A, "again"); err = R0["err"]
def mixed(x, share, w):
    a_, l_ = x("all"), x("list"); q = p[:, None]; fail = (a_ - q * l_) / (1 - q); d = (share - p)[:, None]; new = w * fail + (1 - w) * l_; return (q * l_ + d * new) / (q + d)
def line(t, share, w, A):
    D = (own("all") + A * sur("all")) - (mixed(own, share, w) + A * mixed(sur, share, w)); q = ranges(ya - D, c) - ranges(yl, c); n = q / err; word = "NOT UNDERSTOOD" if np.any(abs(n) > 3) else "UNDERSTOOD" if np.all(abs(n) <= 2) else "CANNOT TELL"
    L.append(f"{t:58s} inner {q[0]:+.2f} ({n[0]:+.1f}), middle {q[1]:+.2f} ({n[1]:+.1f}), outer {q[2]:+.2f} ({n[2]:+.1f}) -> {word}")
line("main program as it is", p, 1, A)
for w in (0.25, 0.5, 0.75, 1.0): line(f"share as in the sky, w = {w}", real, w, A)
bl = np.array(json.load(open(os.path.join(HERE, "second_program", "b3_sec5.json")))["share"])
for w in (0.5, 1.0): line(f"share as in the blind program, w = {w}", bl, w, A)
for w in (0.5, 1.0): line(f"share as in the sky, blind program's A 0.637, w = {w}", real, w, .637)
far = lambda x: ranges(x, c)[2]; L.append(f"beyond 1.1 Mpc, no factor: made ALL {far(own('all') + sur('all')):.2f}, made list {far(own('list') + sur('list')):.2f}, made list with the sky's share and w = 1 {far(mixed(own, real, 1) + mixed(sur, real, 1)):.2f}")
open(os.path.join(HERE, "env3_compare.out"), "w").write("\n".join(L) + "\n"); print("\n".join(L))

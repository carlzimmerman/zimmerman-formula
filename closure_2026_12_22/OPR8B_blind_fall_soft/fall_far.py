"""OPR8B check (b), second half: the far amplitude. Two charges far apart: force over A1 A2 (1 + D) exp(-D)/D^2 on three meshes, carried on to mesh zero. python3 -B fall_far.py -> fall_far.out"""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); OUT = []
from fall_table import pair, fam, th
for Q, D in ((1e-4, 10.), (.02, 10.), (.2, 10.), (.02, 16.), (.2, 16.)):
    v = []
    for al in (.16, .08, .05): p, f0, _ = pair(Q, D, al); v.append(p.f_mid() / f0)
    e = v[2] + (v[2] - v[1]) / ((.08 / .05) ** 2 - 1); s = f"theta {th:g} Q {Q:g} mu d {D:g}: C at mesh .16 .08 .05: {v[0]:.4f} {v[1]:.4f} {v[2]:.4f}; carried on to zero {e:.4f}"; print(s, flush=True); OUT.append(s)
open(f"{HERE}/fall_far_{th:g}.out", "w").write("\n".join(OUT) + "\n")

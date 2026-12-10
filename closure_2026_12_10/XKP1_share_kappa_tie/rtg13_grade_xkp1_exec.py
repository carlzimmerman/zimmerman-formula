#!/usr/bin/env python3
"""XKP1 worker shim: executes RTG13's rtg13_grade.py text unchanged with this folder as its HERE (so temporary work dirs and
caches stay in this folder). Used only as the --worker target of xkp1_g13a.py. Adopts nothing."""
import os
RT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py")
exec(compile(open(RT).read(), os.path.abspath(RT), "exec"), {"__file__": os.path.abspath(__file__), "__name__": "__main__"})

"""R4 part 3: speed and vertical pull at the Sun together, per law, on RKZ3's nine census variants and McMillan's row. Usage: python3 -B r4_joint.py"""
import sys,os; sys.dont_write_bytecode=True; import numpy as np, importlib.util, r4_mw as W
C=W.C; av=sys.argv; sys.argv=["rkz4",W.ROOT,"stage1"]; s=importlib.util.spec_from_file_location("rkz4",os.path.join(W.ROOT,"closure_2026_12_08/RKZ4_vertical_force_radial_profile/rkz4.py")); K=importlib.util.module_from_spec(s); s.loader.exec_module(K); sys.argv=av
def tf(n): t=K.r3.tab(n); return lambda R,z:(lambda p:(-t["iR"](p)/C.ACC,-t["iz"](p)/C.ACC))(np.column_stack([np.clip(np.atleast_1d(R),t["R"][0],t["R"][-1]),np.clip(np.zeros_like(np.atleast_1d(R))+z,t["z"][0],t["z"][-1])]))
L=["speed at the Sun (km/s; record 227.4 +- 6.9, OCR1C) / pull at 1.1 kpc (66.4 +- 2.2); distances added in squares, in errors"]
for f in W.FT:
    for v in ("H1_s0","H2_s0","H3_s0","H3_sp","mcm"):
        m=W.Mod(tf("N__"+v),tf(f"L_{f}__{v}"),C.A0[f],np.linspace(1,17,161)); o=[]
        for x in ("action","rule","cloud","round"): V=float(np.sqrt(W.R0*m.tot(x,W.R0,0)[0][0])); k=float(m.tot(x,W.R0,1.1)[1][0]*W.CONV); o.append(f"{x} {V:.0f} / {k:.1f} ({np.hypot((V-227.4)/6.9,(k-66.4)/2.2):.1f})")
        L.append(f" {f:9s} {v:6s} "+"; ".join(o))
print("\n".join(L)); open(os.path.join(W.H,"r4_joint.out"),"w").write("\n".join(L)+"\n")

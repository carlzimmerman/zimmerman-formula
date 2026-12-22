"""NWT31: the share of the lump the Milky Way alone would need -> nwt31_mw.out"""
import sys; sys.argv=["x"]
from nwt31_mw import *
o=["s for which the Milky Way alone sits within 1 sigma of the published 20 kpc value (two-sided range of the sealed baryons), cf 0.8 and 1"]
for f in FEET:
  for a in "MN":
    for cf in (.8,1.): r=s_alone(dict(arm=a,ruler="none",val=0.,s=1.,cf=cf,con=True,ext=False,bud="a"),f); o.append(f"[{f}] arm {a} cf {cf}: "+("none" if r is None else f"{r[0]:.2f} to {r[1]:.2f}"))
print("\n".join(o)); open("nwt31_mw.out","w").write("\n".join(o)+"\n")

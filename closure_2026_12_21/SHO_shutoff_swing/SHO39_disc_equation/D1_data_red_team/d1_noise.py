"""D1: which noise model do the set-A galaxies themselves prefer (A free), and what are the two numbers there? Then: one noise size per galaxy, by quarters of the sample. python3 d1_noise.py"""
import json,os,d1_core as D,d1_real as Q,numpy as np
o=[]
for f in (.06,.08,.11,.155):
    for r in (.95,.98,.99,.995):
        v=Q.withnoise((f,r),dict(nb=300)); o.append([f,r]+[[v[z]["f"],*v[z]["A"]] for z in ("clean","beyond")])
b=[min(q[i][0] for q in o) for i in (2,3)]
for q in o: print(f"noise {q[0]:.3f}, r {q[1]:.3f}: "+"  |  ".join(f"{z} -2lnL {q[i][0]-b[i-2]:+7.1f}  A {q[i][1]:+.2f} +- {q[i][2]:.2f}" for i,z in ((2,"clean"),(3,"beyond"))),flush=True); D.log([(z,q[i][1],q[i][2],f"-2lnL {q[i][0]:.1f}") for i,z in ((2,"clean"),(3,"beyond"))],"noise model",f"f {q[0]} r {q[1]}")
json.dump(o,open(os.path.join(D.HERE,"parts","noise.json"),"w"))

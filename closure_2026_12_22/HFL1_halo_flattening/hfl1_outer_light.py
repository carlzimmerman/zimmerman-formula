"""HFL1: outer light and satellites of isolated red galaxies, read from the vector Fig. 4 of Wang et al. 2021 (arXiv:2104.05355). python3 -I hfl1_outer_light.py paper.pdf outer_light.tsv"""
import fitz,sys,numpy as np
p=fitz.open(sys.argv[1])[10]; PX=[(108.25,227.11),(227.11,345.96),(345.96,464.82)]; PY=[(97.24,209.96),(209.96,322.68)]; T=[]; C=[]
for g in p.get_drawings():
    c=g.get("color"); w=round(g.get("width") or 0,2); it=g["items"]
    if c is None or any(i[0]!="l" for i in it): continue
    k=tuple(round(v) for v in c)
    if k==(0,0,0) and len(it)==1 and w in(.46,.35): T.append((w,it[0][1].x,it[0][1].y,it[0][2].x,it[0][2].y))
    if len(it)>=5 and w==.87: C.append((k,sorted({(round(q.x,2),round(q.y,2)) for i in it for q in i[1:3]})))
big=[t for t in T if t[0]==.46]; xm=sorted({round(t[1],2) for t in big if abs(t[1]-t[3])<.01}); ym=sorted({round(t[2],2) for t in big if abs(t[2]-t[4])<.01}); print("x ticks",xm); print("y ticks",ym)
NAME={(1,0):("11.1-11.4",459.08),(2,0):("10.8-11.1",288.16),(0,1):("10.5-10.8",214.80),(1,1):("10.2-10.5",173.18)}; WHO={(1,0,0):"stars",(1,0,1):"satellites",(0,0,1):"stars_blue"}
f=open(sys.argv[2],"w"); f.write("# logM_bin which r_kpc Sigma_Msun_per_kpc2   (isolated red galaxies unless marked blue; radius scale R200,mock of the paper's Table 1)\n")
for k,P in C:
    if k not in WHO: continue
    x=np.array([q[0] for q in P]); y=np.array([q[1] for q in P]); i=[j for j,(a,b) in enumerate(PX) if a-1<x.mean()<b+1][0]; j=0 if y.min()<205 and y.mean()<209 else 1
    if (i,j) not in NAME: continue
    xt=[v for v in xm if PX[i][0]-.5<=v<=PX[i][1]+.5]; y5,dy=((191.83,18.915) if j==0 else (296.02,20.49)); dx=xt[-1]-xt[-2]          # height of the 1e5 tick and size of a decade in the two rows; right frame edge = R200
    X=(x-xt[-1])/dx; Y=5+(y5-y)/dy; ok=X<=0; X,Y=X[ok],Y[ok]
    n,r2=NAME[i,j]
    for a,b in zip(X,Y): f.write(f"{n} {WHO[k]} {10**a*r2:.3f} {10**b:.4e}\n")
    print(n,WHO[k],"r",(10**X*r2).round(1).tolist(),"log S",Y.round(2).tolist())

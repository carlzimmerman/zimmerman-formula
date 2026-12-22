"""E7: what earns the round shape its gain beyond two disc lengths and its loss inside. Set A. Rerun: python3 e7_who.py 1|2|3|4 > e7_who_K.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[H,L]; os.chdir(L)
import numpy as np, s39_try as Y, s39_fit as F, s39_round as D, s39_ord as O, s39_vars as W
R0=Y.load("E7round"); LOW=O.LOW; IN,OUT=F.IN,F.OUT; IDX=np.array([.5,1,1.5,2,2.5,3,4,5,6,8]); IDY=2*np.array([6.7,1.0,-1.8,-3.4,-4.3,-4.8,-4.9,-4.3,-3.5,-2.1])/100     # e7_media.out, GM/Rd2a0 0.3
def part(tab,w,smooth):
    def f(x):
        t=tab(x); S=F.smoother(x["R"]/x["Rd"],w) if len(x["R"])>2 else np.eye(len(x["R"])); u=np.einsum("rk,ijk->ijr",S,t); return u if smooth else t-u
    return f
broad=lambda x:np.broadcast_to(np.interp(x["R"]/x["Rd"],IDX,IDY),x["T"].shape).copy()
def excess(x):                                                        # part of the shape that a plain exponential disc does not have
    return R0(x)-broad(x)
Y.SAM.update({"beyond, not last 2":lambda x:OUT(x)&(np.arange(len(x["R"]))<len(x["R"])-2),"beyond, R<0.7 R_last":lambda x:OUT(x)&(x["R"]<.7*x["R"][-1]),"beyond, R>0.7 R_last":lambda x:OUT(x)&(x["R"]>=.7*x["R"][-1]),"beyond, 2 to 4 Rd":lambda x:OUT(x)&(x["R"]<4*x["Rd"]),
 "clean inside <0.5 Rd":lambda x:LOW(x)&(x["R"]<.5*x["Rd"]),"clean inside >0.5 Rd":lambda x:LOW(x)&IN(x)&(x["R"]>=.5*x["Rd"]),"clean inside >1 Rd":lambda x:LOW(x)&IN(x)&(x["R"]>=x["Rd"]),"clean >0.5 Rd":lambda x:O.CLEAN(x)&(x["R"]>=.5*x["Rd"]),"clean >1 Rd":lambda x:O.CLEAN(x)&(x["R"]>=x["Rd"])})
if __name__=="__main__":
    k=sys.argv[1]; s=lambda n,t,z:Y.score(n,t,"E7 cause",constants="diagnostic",log="E7",samples=z,procs=1)
    if k=="1":
        s("E7round",R0,("beyond, not last 2","beyond, R<0.7 R_last","beyond, R>0.7 R_last","beyond, 2 to 4 Rd"))
        for w in (.5,1.): s(f"E7round smooth part {w}",part(R0,w,True),("beyond","clean inside")); s(f"E7round ripples {w}",part(R0,w,False),("beyond","clean inside"))
    elif k=="2":
        s("broad shape of an ideal disc",broad,("beyond","clean inside","clean")); s("E7round minus ideal shape",excess,("beyond","clean inside"))
    elif k=="3":
        s("E7round",R0,("clean inside <0.5 Rd","clean inside >0.5 Rd","clean inside >1 Rd","clean >0.5 Rd","clean >1 Rd"))
        s("shape: extra pull round",D.V4["extra pull round"],("clean inside >0.5 Rd","clean >0.5 Rd","clean >1 Rd"))
    else:
        for z in ("beyond","clean inside"):
            r=Y.one(z,R0); e=sorted(r["each"].items(),key=lambda q:-q[1]); print(z,"most gained",[(a,round(b,1)) for a,b in e[:6]],"most lost",[(a,round(b,1)) for a,b in e[-6:]])
            fg=[]; dv=[]
            for n,b in r["each"].items(): x=F.NM[n]; c=Y.SAM[z](x); fg.append(np.median(np.clip(x["g"][c]/x["R"][c]/W.yb(x,2,2)[1][c],-1,1))); dv.append(b)
            fg,dv=np.array(fg),np.array(dv); m=np.median(fg); print(f"   gas share of Newton's pull above / below its median {m:.2f}: gain {dv[fg>=m].sum():+.1f} / {dv[fg<m].sum():+.1f}; negative or zero gas pull somewhere: {sum((F.NM[n]['g'][Y.SAM[z](F.NM[n])]<=0).any() for n in r['each'])} galaxies, gain {sum(b for n,b in r['each'].items() if (F.NM[n]['g'][Y.SAM[z](F.NM[n])]<=0).any()):+.1f}")
        for lo,hi in ((0,.25),(.25,.5),(.5,1),(1,2),(2,3),(3,4),(4,6),(6,20)):
            v=[]; h=[]
            for n in F.names("A"):
                x=F.NM[n]; c=F.C.used(x)&(x["R"]/x["Rd"]>=lo)&(x["R"]/x["Rd"]<hi)&O.CLEAN(x); v+=list(50*R0(x)[2,2][c]); h+=list(50*(x["T"][2,2][c]))
            print(f"   R/Rd {lo}-{hi}: {len(v)} clean points, shape in ln V per cent: median {np.median(v):+.1f}, 16-84 {np.round(np.percentile(v,[16,84]),1)}, action's {np.median(h):+.1f}")

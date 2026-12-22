"""R7 step 2: scan on set A. r7_scan.py NAME PROCS   every row is logged in parts/trials_R7.tsv, misses included"""
import os,sys,time,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import r7_core as K
Y,F,Z4,L=K.Y,K.F,K.Z4,K.L
LISTS=dict(
 ends=[("drag","orb",1,"zero",.1)]+[("drag","orb",1,"one",h) for h in (.05,.1,.2,.4)],
 drag=[("drag",k,x,f,h) for h in (.1,.3) for f in ("rate","sq") for k,X in (("orb",(.0025,.005,.01,.02,.04)),("stream",(.0025,.005,.01,.02,.04)),("lump",(.5,1,2,4,8))) for x in X],
 belt=[("belt","fixed",x,"-",0) for x in (.2,.3,.4,.5,.6,.7,.8,.9)],
 beltset=[("belt",k,x,f,0) for f in ("rate","sq") for k,X in (("orb",(.0025,.005,.01,.02,.04)),("stream",(.0025,.005,.01,.02,.04)),("lump",(.5,1,2,4,8))) for x in X],
 act=[("act",k,x,f,0) for f in ("rate","sq") for k,X in (("orb",(.005,.01,.02,.04)),("stream",(.005,.01,.02,.04)),("lump",(1,2,4,8))) for x in X],
 power=[("act",f"pow{p}",x,"sq",0) for p in (-1,-.5,0,.5,1,1.5) for x in (1,1.5,2,3,4)])
def job(a):
    (st,k,x,f,h),z=a; t=dict(drag=lambda:K.drag(k,x,f,h),belt=lambda:K.belt(k,x,f),act=lambda:K.act(k,x,f))[st](); r=Y.one(z,t,nb=2); e=np.array(sorted(r["each"].values(),reverse=True)); return a,r,e[3:].sum(),e.sum()/(e.std()*np.sqrt(len(e)))
if __name__=="__main__":
    from multiprocessing import get_context
    M=LISTS[sys.argv[1]]; J=[(m,z) for m in M for z in Z4]; t0=time.time()
    with get_context("fork").Pool(int(sys.argv[2])) as p: R={a:v for a,*v in p.imap_unordered(job,J,chunksize=1)}
    f=os.path.join(L,"parts","trials_R7.tsv"); new=not os.path.exists(f)
    with open(f,"a") as h:
        if new: h.write("\t".join(Y.COLS)+"\n")
        for (m,z),(r,b,e) in ((j,R[j]) for j in J):
            h.write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),f"{dict(drag='mass-conserving settling into a layer',belt='mass-conserving belt',act='settling to the action')[m[0]]}, {m[1]}, {m[3]}"+(f", thickness {m[4]}" if m[4] else ""),"R7 drag of the disc",f"scale {m[2]} FITTED",z,r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
    for m in M:
        print(f"{m[0]:4s} {m[1]:7s}{m[2]:<7g}{m[3]:5s}{'h '+str(m[4]) if m[4] else '':6s}",end="")
        for z in Z4: r,b,e=R[(m,z)]; print(f" | {z} {r['gain']:+6.1f} ({e:+.1f}e, {b:+6.1f}) T {r['left'][0]:+.2f} a0 {r['a0']:.2f}",end="")
        print()
    print(f"{len(J)} fits, {time.time()-t0:.0f} s")

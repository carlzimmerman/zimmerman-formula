"""HFL1: tables of A(R) and DeltaSigma(R) for the galaxy models (units of r_M and a0/G). python3 hfl1_tables.py OUT.npz [processes]"""
import sys,os,warnings; warnings.filterwarnings("ignore")
import numpy as np; import multiprocessing as mp
import hfl1_law as H
HERE=os.path.dirname(os.path.abspath(__file__)); TR=np.geomspace(.08,3.,8); QR=[.25,.4,.55,.7,.85]; TB=np.geomspace(.15,2.5,6); FG=[1.3,.65,.33]; X=np.geomspace(.3,300,241)
A0={"canonical":9.3603e-11,"alt":1.1312e-10}; SIG={k:v*3.0856775814913673e16/1e6/4.30091e-3 for k,v in A0.items()}     # a0/G in Msun/pc^2
def light():
    T={}
    for l in open(os.path.join(HERE,"outer_light.tsv")):
        if l[0]!="#": q=l.split(); T.setdefault((q[0],q[1]),[]).append((float(q[2]),float(q[3])))
    return {k:np.array(v) for k,v in T.items()}
def measured(name,scale):
    a=light()[name,"stars"]; a=a[a[:,1]>1e4]; lr,ls=np.log(a[:,0]/scale),np.log(a[:,1]); s0,s1=(ls[1]-ls[0])/(lr[1]-lr[0]),(ls[-1]-ls[-3])/(lr[-1]-lr[-3]); s0=max(s0,-1.2); s1=min(s1,-2.5)
    def I(R): x=np.log(np.maximum(R,1e-300)); return np.exp(np.where(x<lr[0],ls[0]+s0*(x-lr[0]),np.where(x>lr[-1],ls[-1]+s1*(x-lr[-1]),np.interp(x,lr,ls))))
    return I
def one(i):
    key,parts,kw=JOBS[i]; sh=H.Shape(H.Body(parts,outer=kw.pop("outer",None)),**kw); t=H.table(sh); return key,np.array([[np.interp(np.log(X),np.log(t[k][0]),t[k][j]) for j in (1,2)] for k in "AQR"]),getattr(sh,"res",0)
def jobs():
    J=[]
    for v,n,qs,kw in (("base",4,QR,{}),("n6",6,[.4,.7],{}),("n2.5",2.5,[.4,.7],{}),("out1.5",4,[.4,.7],dict(outer=(3,1.5))),("out0.7",4,[.4,.7],dict(outer=(3,.7))),("efe",4,[.4,.7],dict(ye=.03**2/1.03))):
        for i,t in enumerate(TR):
            for q in qs: J.append((("red",v,i,q),[(1,t,q,H.sersic(n))],dict(kw)))
    M={"10.2-10.5":10.31,"10.5-10.8":10.63,"10.8-11.1":10.95,"11.1-11.4":11.25}
    for n,lm in M.items():
        for f in A0:
            for q in (.4,.7): s=5.; rM=np.sqrt(10**lm/SIG[f])/1e3; J.append((("seen",n,f,q),[(1,s/rM,q,measured(n,s))],{}))
    for c,g in enumerate(FG):
        for v,L,ff,kw in (("base",2,1,{}),("long",3,1,{}),("nogas",2,0,{}),("efe",2,1,dict(ye=.03**2/1.03)),("out1.5",2,1,dict(outer=(3,1.5))),("out0.7",2,1,dict(outer=(3,.7)))):
            for i,t in enumerate(TB): p=[(1/(1+g*ff),t,.2,H.sersic(1))]+([(g/(1+g),L*t,.2,H.sersic(1))] if ff else []); J.append((("blue",v+str(c),i,.2),p,dict(kw)))
    return J
if __name__=="__main__":
    JOBS=jobs(); print(len(JOBS),"models"); P=mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv)>2 else 4); o={}; w=0
    for k,a,r in P.imap_unordered(one,range(len(JOBS)),chunksize=2): o["|".join(str(x) for x in k)]=a.astype(np.float32); w=max(w,r)
    np.savez_compressed(sys.argv[1],X=X,**o); print("largest residual",w)

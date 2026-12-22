"""HFL2, after the fact, decides nothing: if the window law is right, how flat must whatever else sits around red galaxies be? HFL1's P2 arithmetic with the window law in place of the action's field. python3 hfl2_rest.py TABLES.npz"""
import numpy as np, hfl2_predict as PD, hfl1_template as TP
RF=np.geomspace(1.,900,700); L=np.log(RF)
def T_of(D): w=RF**4*D; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])+w[0]/3; return (4*D-np.gradient(D,L)-12*I/RF**4)/4
B=TP.load(); PR=TP.PR
for foot in ("canonical","alt"):
    for ups in (.8,1.,1.3,1.7):
        R={}
        for z in range(3):
            for m in range(3):
                b=B["red",z,m]; a=b["all"]; ok=(a[:,0]>28)&(a[:,0]<800); c=np.polyfit(np.log(a[ok,0]),np.log(a[ok,3]),4); lo=np.log(31.); s=np.polyval(np.polyder(c),lo); Do=np.exp(np.where(L>lo,np.polyval(c,L),np.polyval(c,lo)+s*(L-lo))); M=PD.model("red",z,m,foot,RF,ups=ups); r=b["r"]; w=b["ok"]/b["e"]**2
                for l,n in enumerate(PD.LAW):
                    Dl=M[l,1]/RF*1e3; Dx=Do-Dl; Dx=np.where(RF<31,np.maximum(Dx,0),Dx); Tx=np.interp(np.log(r),L,T_of(Dx))*r/1e3; S=np.where(b["ok"],b["s"]-np.interp(np.log(r),L,M[l,0]),0); k=(w*Tx**2).sum(); R[n,z,m]=((w*S*Tx).sum()/k,k**-.5,np.interp(np.log(43.),L,Dl/Do),np.interp(np.log(100.),L,Dl/Do),np.interp(np.log(r[-1]),L,Dl/Do),TP.fit(b,np.interp(np.log(r),L,M[l,0]))[0])
        for n in PD.LAW:
            q=np.array([[R[n,z,m] for m in range(3)] for z in range(3)]); w=np.array([[1/PR["red"][z][m][1]**2 for m in range(3)] for z in range(3)])
            print(f"{foot:9s} stars x{ups} {n:9s} law alone f = {(w*q[...,5]).sum()/w.sum():.3f}, its share of the round signal at 43, 100 kpc/h and last point {np.median(q[...,2]):.2f} {np.median(q[...,3]):.2f} {np.median(q[...,4]):.2f} | the rest needs f_x by column "+", ".join("%.2f +- %.2f"%TP.comb(q[:,m,0],q[:,m,1]) for m in range(3))+" | all %.2f +- %.2f"%TP.comb(q[...,0].ravel(),q[...,1].ravel()))

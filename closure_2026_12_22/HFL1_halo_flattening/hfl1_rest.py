"""HFL1 P2: the round signal of the same lenses minus the law's own halo is 'the rest'; which flattening ratio must it have? python3 hfl1_rest.py cache/tables.npz"""
import sys,os,json,warnings; warnings.filterwarnings("ignore")
import numpy as np
import hfl1_template as TP, hfl1_predict as PD
ED=PD.ED; RF=np.geomspace(1.,900,700); L=np.log(RF); OUT={}
def T_of(D):
    """template of a homologous elliptical mass with round signal D(r) = DeltaSigma: [4D - D' - 12 r^-4 Int r^4 D dln r]/4"""
    w=RF**4*D; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])+w[0]/3; return (4*D-np.gradient(D,L)-12*I/RF**4)/4
if __name__=="__main__":
    B=TP.load(); PR=TP.PR
    # known answer: the template of an NFW from its own round signal
    d,t,_=TP.nfw(10**12.5,.5,RF); w=(RF>40)&(RF<250); print("known answer, NFW template from its round signal: largest error %.4f"%abs(T_of(d)[w]/t[w]-1).max())
    d=1/RF; print("known answer, 1/r signal gives 1/4: %.5f"%(T_of(d)[w]*RF[w]).mean())
    for foot in ("canonical","alt"):
        for ups in (1.,1.7):
            for law in ("FLAT-A","ROUND"):
                R={}
                for (t,z,m),b in B.items():
                    a=b["all"]; ok=(a[:,0]>28)&(a[:,0]<800); c=np.polyfit(np.log(a[ok,0]),np.log(a[ok,3]),4); rms=np.std(np.log(a[ok,3])-np.polyval(c,np.log(a[ok,0]))); lo=np.log(31.); s=np.polyval(np.polyder(c),lo); Do=np.exp(np.where(L>lo,np.polyval(c,L),np.polyval(c,lo)+s*(L-lo)))   # h Msun/pc^2
                    M=PD.model(t,z,m,foot,RF,ups=ups); l=PD.LAW[law]; Dl=M[0 if law=="ROUND" else l,1]/RF*1e3; Sl=M[l,0];   # ROUND: the law's extra pull is there at full size, only without flattening
                    Dx=Do-Dl; r=b["r"]; k=np.interp(np.log(r),L,Dl/Do)
                    Dx=np.where(RF<31,np.maximum(Dx,0),Dx); Tx=np.interp(np.log(r),L,T_of(Dx))*r/1e3; S=b["s"]-np.interp(np.log(r),L,Sl); w=b["ok"]/b["e"]**2; S=np.where(b["ok"],S,0); n=(w*Tx**2).sum(); R[t,z,m]=((w*S*Tx).sum()/n,n**-.5,(w*Tx*b["T"]).sum()/(w*b["T"]**2).sum(),k[0],k[-1],np.interp(np.log(100.),L,Dl/Do),rms)
                for t in (("red","blue") if law=="FLAT-A" else ("red",)):
                    for m in range(3):
                        cells=[(t,z,m) for z in range(3)]; q=np.array([R[c] for c in cells]); f,e=TP.comb(q[:,0],q[:,1]); w=1/np.array([PR[t][z][m][1] for z in range(3)])**2; sh=(w*q[:,2]).sum()/w.sum()
                        word="" if t=="blue" else ("TOO FLAT" if f-3*e>1 else "ROUND" if f+3*e<.3 else "SATELLITE-LIKE" if f+2*e>=.3 and f-2*e<=1 else "NOT SETTLED")
                        OUT[f"{foot}|{ups}|{law}|{t}|{m}"]=dict(f=f,e=e,share=sh,ratio=[list(map(float,x[3:6])) for x in q],word=word)
                        print(f"P2 {foot} stars x{ups} {law} {t} {ED[t][m]}-{ED[t][m+1]}: law's halo / measured round signal at 43, 100, last r (three redshifts)"," ".join(f"{x[3]:.2f}/{x[5]:.2f}/{x[4]:.2f}" for x in q),f"| share of the rest in the shape signal {sh:.2f} | the rest needs f_x = {f:.2f} +- {e:.2f} {word}")
                    if t=="red": q=np.array([R[t,z,m] for z in range(3) for m in range(3)]); print(f"P2 {foot} stars x{ups} {law} all red: f_x = %.2f +- %.2f"%TP.comb(q[:,0],q[:,1]))
    json.dump(OUT,open(os.path.join(PD.HERE,"hfl1_rest.json"),"w"),indent=0)

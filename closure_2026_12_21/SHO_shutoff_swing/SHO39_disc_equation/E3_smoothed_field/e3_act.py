"""the action (AQUAL, as the stored T) and the settling rule's ingredients with the smooth gas of e3_gas.py; also the ring fit redone on the smooth disc's own V_gas (what the rings do to a disc known to be smooth). python e3_act.py PART OF"""
import os,sys; import e3_core as E, e3_gas as Q, numpy as np, s39_try as Y, sho23_field as SF; S=E.S; F=Y.F
def aq(g,M,a0,P): return g.aqual(M,a0,"simple",P=P)
for n in F.names("A")[int(sys.argv[1])::int(sys.argv[2])]:
    f=os.path.join(Q.OUT,f"e3act_{n}.npz")
    if os.path.exists(f): continue
    z=np.load(os.path.join(Q.OUT,f"e3gas_{n}.npz")); m=Y.model(n); g=m.g; R=m.R; gg=g.gplane(g.newton(z["M"]),R); cum=lambda M:np.interp(R,g.rf,np.concatenate([[0],2*M.sum(1).cumsum()])); o={k:np.full((5,5,len(R)),np.nan) for k in ("T","gN","act","msph")}; res=0; Mb=np.zeros((5,5)); lnT=lambda a,b,a0:np.where((a>0)&(b>0),np.log(np.where(a>0,a,1)/np.where(b>0,S.nu_s(np.maximum(b,1e-9)/a0)*b,1)),np.nan); P=None
    for i,U in enumerate(SF.UN):
        M=z["M"]+U*m.Md+1.4*U*m.Mb; gN=gg+U*m.gc[1]+1.4*U*m.gc[2]
        for j,a in enumerate(SF.AN):
            a0=a/S.ACC; P,r,_=aq(g,M,a0,P); res=max(res,r); A=g.gplane(P,R); o["T"][i,j]=lnT(A,gN,a0); o["gN"][i,j]=gN; o["act"][i,j]=A; o["msph"][i,j]=cum(M); Mb[i,j]=2*M.sum()
    a0=SF.AN[2]/S.ACC; U=.5; st=U*m.Md+1.4*U*m.Mb; gs=U*m.gc[1]+1.4*U*m.gc[2]; P,_,_=aq(g,m.Mg+st,a0,P); own=lnT(g.gplane(P,R),m.gc[0]+gs,a0)
    y=dict(Y._models[n]); y["g"]=z["g2"]; k=SF.Model(y); P,_,_=aq(g,k.Mg+st,a0,P); mock=lnT(g.gplane(P,R),k.gc[0]+gs,a0)
    np.savez(f,R=R,g2=gg*R,res=res,Mb=Mb,own=own,mock=mock,**o)

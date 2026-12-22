"""Halo shapes of red galaxies (Euclid, arXiv:2612.06413; 0.146 +- 0.015 of the starlight's stretch) under balls round the centre with counted halos. First estimate, not blind, unreviewed.
The pulls of T1 and T2 point at the centre, so their part of the round signal carries no stretch (the push from D is left out). The counted halo carries f_x of the starlight's stretch: 0.195 for simulated halos matched to real red galaxies, 0.285 raw (arXiv:1507.04301).
Two readings: over the measured round signal, as Euclid gives it, and over the model's own round signal. The stars' own l = 2 pull is left out; it can only add. python3 -W ignore shape.py"""
import os,sys,io,contextlib,math; HERE=os.path.dirname(os.path.abspath(__file__)); C22=os.path.join(HERE,"..",".."); H4=os.path.join(C22,"HFL4_peaked_window_halo_shape"); sys.path[:0]=[H4,os.path.join(C22,"BLW_window_law","BLW6_with_cold")]; sys.argv=["x",os.path.join(H4,"cache","tables4.npz"),"/dev/null"]; sys.dont_write_bytecode=True
with contextlib.redirect_stdout(io.StringIO()): import hfl4_predict as P4
import blw6_lib as L6, numpy as np; P3,P2,TP=P4.P3,P4.P2,P4.TP; h=.67; GK=4.30091e-6; A0=dict(canonical=9.3603e-11*3.0857e19/1e6,alt=1.1312e-10*3.0857e19/1e6); law=lambda b,a: b/2+np.sqrt(b*b/4+a*b); RF=np.geomspace(1.,900,500); L=np.log(RF); r=np.geomspace(.3,3e4,900); Rk=RF/h
def T_of(D): w=RF**4*D; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])+w[0]/3; return (4*D-np.gradient(D,L)-12*I/RF**4)/4
def delta(M):
    """DeltaSigma (Msun/pc^2) at Rk from an enclosed mass M(r): thin shells, each a cylinder mass"""
    dm=np.diff(M); a=np.sqrt(r[1:]*r[:-1]); q=np.minimum(Rk[:,None]/a[None,:],1); inside=1-np.sqrt(np.maximum(1-q*q,0)); cyl=M[0]+(dm*inside).sum(1); return (cyl-np.gradient(cyl,np.log(Rk))/2)/(math.pi*Rk**2)/1e6
MEMO={}
def parts(Mb,foot,sig,X1,z=.3):
    k=(round(math.log10(Mb),3),foot,sig,X1)
    if k in MEMO: return MEMO[k]
    a0=A0[foot]; M2=L6.m200(Mb); C=L6.coldin(M2,r,z); b=GK*Mb/r**2; c=GK*C/r**2; N=b+c; s=(2*math.pi*r*r/3)**1.5; t1=(1+X1*6.7*s/Mb)**-1.5*np.maximum(law(b,a0)-N,0) if X1 else 0*r; t2=(1+43.*s/(Mb+C))**-1.5*np.maximum(law(sig*N,a0)-N,0) if sig else 0*r
    MEMO[k]=[delta(np.full_like(r,Mb)),delta(C),delta(t1*r*r/GK),delta(t2*r*r/GK)]; return MEMO[k]
if __name__=="__main__":
    M0=np.full_like(r,1e11); print("control, point mass, DeltaSigma over M/(pi R^2):",(delta(M0)*1e6*math.pi*Rk**2/1e11)[[50,250,450]].round(4)); W=np.array([[1/P3.PR["red"][z][m][1]**2 for m in range(3)] for z in range(3)]); print("measured, all red: 0.146 +- 0.015; no law, halo alone over its own signal: 0.195 (0.285)")
    for foot in A0:
        for lab,sig,X1 in (("counted halos, no law",0,0),("T1 + T2, sigma 0.05",.05,100),("T1 alone, X = 1",0,1)):
            for ups in (1.,1.7):
                q=np.zeros((3,3,7))
                for z in range(3):
                    for m in range(3):
                        b=P3.B["red",z,m]; a=b["all"]; ok=(a[:,0]>28)&(a[:,0]<800); c=np.polyfit(np.log(a[ok,0]),np.log(a[ok,3]),4); lo=np.log(31.); s=np.polyval(np.polyder(c),lo); Do=np.exp(np.where(L>lo,np.polyval(c,L),np.polyval(c,lo)+s*(L-lo))); lm,w=P2.hist("red",z,m); w=w/w.sum(); D=np.zeros((4,len(RF)))
                        for x,y in zip(lm,w):
                            if y>1e-4: D+=y*np.array(parts(10**x*ups,foot,sig,X1))
                        Do_=Do; tot=D.sum(0)/h; Th=T_of(D[1]/h); To=T_of(Do_); Tt=T_of(tot); rr=b["r"]; S=lambda T: np.interp(np.log(rr),L,T)*rr/1e3; ww=np.where(b["ok"],1/b["e"]**2,0); f=lambda T,B: (ww*S(T)*S(B)).sum()/(ww*S(B)**2).sum()
                        q[z,m]=(f(Th,To),f(Th,Tt),*(np.interp(np.log(x),L,tot/Do_) for x in (43.,100.)),*(np.interp(np.log(x),L,D[1]/D.sum(0)) for x in (43.,100.)),np.interp(np.log(100.),L,D[3]/D.sum(0)))
                A=(W[...,None]*q).sum((0,1))/W.sum(); print("%-9s %-22s stars x%.1f: stretch over the measured signal %.3f (%.3f), over the model's own %.3f (%.3f) | model over measured round signal at 43, 100 kpc/h %.2f %.2f | halo's share %.2f %.2f, T2's at 100 %.2f"%(foot,lab,ups,.195*A[0],.285*A[0],.195*A[1],.285*A[1],*A[2:7]),flush=True)

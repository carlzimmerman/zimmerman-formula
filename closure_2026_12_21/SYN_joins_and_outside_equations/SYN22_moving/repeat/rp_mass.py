"""Milky Way inside-radius mass from RFX1's inventory (own code), as a sum of Gaussians; also Hernquist halos."""
import numpy as np
from scipy.optimize import nnls
from scipy.special import erf
def mw_shell(ngrid=700):
    """mass inside r (Msun, kpc): bulge + thin, thick, HI, H2 discs, mass counted inside spheres"""
    r=np.geomspace(.05,200,220); pc2=1e6; out=9.23e9*r**2/(r+.70)**2; g=0
    def disc(S,zd,kind):
        R=np.linspace(1e-4,60,6001); w=2*np.pi*R*S(R)*(R[1]-R[0]); m=[]
        for a in r:
            k=R<a; h=np.sqrt(a*a-R[k]**2); m.append((w[k]*(1-np.exp(-h/zd) if kind=="exp" else np.tanh(h/2/zd))).sum())
        return np.array(m)
    out=out+disc(lambda R:896*pc2*np.exp(-R/2.5),.3,"exp")+disc(lambda R:183*pc2*np.exp(-R/3.02),.9,"exp")
    def gas(S8,Rm,Rd): return lambda R:S8*pc2*np.exp(-Rm/R-R/Rd+Rm/8.33+8.33/Rd)
    g=disc(gas(10.,4.,7.),.085,"s")+disc(gas(2.,12.,1.5),.045,"s"); return r,out,g
gin=lambda x:erf(x)-2/np.sqrt(np.pi)*x*np.exp(-x*x)
np.seterr(all='ignore')
def fit(r,M,sig):
    A=gin(r[:,None]/np.sqrt(2)/sig[None]); w=1/M; Mt=M[-1]
    A2=np.r_[A*w[:,None],100*np.ones((1,len(sig)))/Mt]; b=np.r_[M*w,100.]; m,_=nnls(A2,b); k=m>0; return m[k],sig[k],abs(A@m/M-1)
def hern(M,a,rt): r=np.geomspace(.1,rt*4,250); m=M*np.minimum(r**2/(r+a)**2/(1),1); return r,m
if __name__=="__main__":
    r,s,g=mw_shell(); print("stars %.4e gas %.4e"%(s[-1],g[-1])); m,sig,e=fit(r,s+g,np.geomspace(.1,60,30)); print(len(m),m.sum(),sig,m/1e10,"max err r>1:",e[r>1].max(),"r>.3",e[r>.3].max())

"""W1: quick view of a ceiling by the spherical rule, extra pull <= (4 pi/3) G rho_w R, put on tables already made (a rule, not an equation; the equation is w1_cap.py). python3 w1_capview.py BASE RHO_W [RHO_W ...]; BASE = action or a W1 key"""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_try as Y, s39_vars as V
b=sys.argv[1]; base=None
if b=="action": base=Y.T
elif b.startswith("mix"):                    # mix:KEY:L = (1 - L) quasi-linear + L companion, before the ceiling
    _,k,l=b.split(":"); l=float(l); q=Y.tables("W1_ql",lambda g,M,a0:g.qumond(M,a0),procs=1); c=Y.load("W1_"+k); base=lambda x:np.log(np.maximum((1-l)*np.exp(q(x))+l*np.exp(c(x)),.05))
else: base=Y.load("W1_"+b)
def make(w):
    top=4*np.pi/3*V.G*w*126.
    def tab(x):
        t=base(x); o=np.empty_like(t)
        for i in range(5):
            for j in range(5): y,g,a=V.yb(x,i,j); r=V.nu(y)*g; o[i,j]=np.log((g+np.minimum(r*np.exp(t[i,j])-g,top*x["R"]))/r)
        return o
    return tab
if __name__=="__main__":
    for w in map(float,sys.argv[2:]): Y.score(f"W1_rule_{b}_cap{w:g}",make(w),"ceiling by the spherical rule",constants=f"rho_w = {w:g} x 126 Msun/kpc^3, FITTED; rule only",log="W1",procs=1,samples=("clean","clean inside","beyond"))

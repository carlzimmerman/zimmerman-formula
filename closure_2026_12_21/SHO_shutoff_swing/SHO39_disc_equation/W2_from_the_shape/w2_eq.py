"""W2: equations and descriptions scored with the shared tool. w2_eq.py contact | switch | T
contact: the adopted action plus a contact term 2 pi G lam^2 rho_b^2, i.e. matter feels Phi - 4 pi G lam^2 rho_b. In a layer of half-thickness h this adds the in-plane pull 2 pi G ell |dSigma/dR| with ell = lam^2/h. ell in kpc, five values, FITTED.
switch: description only (no static action gives it): T times [1 - (t_orb H0 / tau)], tau five values."""
import sys; import w2_vars as v, numpy as np
Y,F,W,O,C,T=v.Y,v.F,v.W,v.O,v.C,v.T
def contact(ell,base=1.):
    def f(x):
        o=np.empty((5,5,len(x["R"])))
        for i in range(5):
            sg=np.maximum(x["gas"],0)+np.exp(C.UN[i])*x["star"]; add=-2*np.pi*W.G*ell*1e6*sg*O.gradln(x,sg,max(.5*x["Rd"],.08*x["R"][-1]))/x["R"]
            for j in range(5):
                y,g,a=W.yb(x,i,j); t=base*x["T"][i,j]; o[i,j]=np.log(np.clip(np.exp(np.nan_to_num(t))+add/(W.nu(y)*g),.3,3.))
        return o
    return f
def switch(tau): return lambda x:np.nan_to_num(x["T"])*(1-np.clip(np.exp(v.var(x)["ln orbital time x H0"])/tau,0,3))
if __name__=="__main__":
    if sys.argv[1]=="contact":
        for l in (.1,.2,.4,.8,1.6): Y.score(f"W2 action + contact ell={l}",contact(l),"E2 layer term",constants=f"ell={l} kpc FITTED (5 values)",log="W2")
    elif sys.argv[1]=="switch":
        for t in (.02,.04,.07,.12,.2): Y.score(f"W2 T switched by orbital time tau={t}",switch(t),"description",constants=f"tau={t} FITTED (5 values)",log="W2")

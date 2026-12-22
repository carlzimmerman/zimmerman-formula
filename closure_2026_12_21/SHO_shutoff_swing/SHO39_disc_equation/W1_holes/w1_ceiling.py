"""(The first table must be T: s39_fit builds each galaxy's noise matrix from a curve with half of the FIRST table, so -2 ln L of builds with different first tables cannot be compared.)
W1: how much can ANY function of R / disc length gain over the round relation on set A, with the two ordinary effects in place? Free steps (hats) in ln(R/Rd); description only (family E6 style), not an equation.
Also single templates that follow gas, surface density and pull. python3 w1_ceiling.py > w1_ceiling.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_fit as F, s39_vars as W, s39_ord as O, s39_try as Y
ND=np.log([.25,.5,.8,1.25,2,3,4.5,8]); hat=lambda m:W.tabf(lambda x,i,j:np.interp(np.clip(np.log(x["R"]/x["Rd"]),ND[0],ND[-1]),ND,np.eye(len(ND))[m])); N=F.names("A")
for z in ("clean","clean inside","beyond"):
    K=[k for k in range(len(ND)) if k!=4 and not (z=="clean inside" and k>4) and not (z=="beyond" and k<4)]
    S=F.build(N,tabs=[Y.T]+[hat(k) for k in K]+[O.ord_("10")],cut=Y.SAM[z]); b=F.fit(S,A=[0.]*(len(K)+1)+[1.],q=None); v=F.fit(S,A=[0.]+[None]*len(K)+[1.],q=None)
    print(f"{z}: free shape gains {b['f']-v['f']:.1f} with {len(K)} numbers | ln V against 2 lengths: "+"  ".join(f"{np.exp(ND[k]):.2f}: {v['val'][1+i]/2:+.3f}({v['err'][1+i]/2:.3f})" for i,k in enumerate(K)),flush=True)
    for n,f in W.VAR.items():
        S=F.build(N,tabs=[Y.T,f,O.ord_("10")],cut=Y.SAM[z]); u=F.fit(S,A=[0.,None,1.],q=None); print(f"   one template with free size: {n:22s} {u['val'][1]:+.3f} +- {u['err'][1]:.3f} gain {b['f']-u['f']:.1f}",flush=True)

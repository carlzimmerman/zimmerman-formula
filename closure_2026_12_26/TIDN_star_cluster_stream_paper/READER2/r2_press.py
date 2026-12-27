"""Second reader: a cluster swings up and down through the disc once in about 85 million years. The paper lays each cluster in the press of its PRESENT height. How different is the press averaged over the swing? Random phase; clusters spread in height with 100 pc (and 70, 150); disc as in the authors' squeeze(), at the Sun's distance."""
import numpy as np
G=4.30091e-3; T=1.6646e-3; rho=lambda z:.041*np.exp(-abs(z)/150)+.043*np.exp(-abs(z)/300)+.012; sq=lambda z:(4*np.pi*G*rho(z)-1.85e-4)/T; g=np.random.default_rng(1)
for s in (70,100,150):
    A=s*np.sqrt(-2*np.log(g.random(200000))); ph=2*np.pi*g.random(200000); z=abs(A*np.sin(ph)); t=np.linspace(0,2*np.pi,65)[:-1]; m=np.zeros(len(A))
    for x in t: m+=sq(A*np.sin(x))/64
    print("spread",s,"pc:"," | ".join("now at %d-%d pc: press now %.2f, over the swing %.2f"%(a,b,sq(z[k]).mean(),m[k].mean()) for a,b in ((0,30),(30,60),(60,120),(120,200),(200,400)) for k in [(z>=a)&(z<b)]))

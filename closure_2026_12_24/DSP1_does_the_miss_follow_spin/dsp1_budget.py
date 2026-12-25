"""DSP1, no vote: how much spin would the turning charge need, against the disc's own spin per mass? From the law only, no measured speeds; the charge is laid round for this estimate.
python3 -W ignore -B dsp1_budget.py     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.argv = [sys.argv[0], "no"]
import dsp1 as S, numpy as np
OUT = []
def print(*a, _p=print): _p(*a, flush=True); OUT.append(" ".join(map(str, a)))
D=S.get(); s=S.sets(D); B=S.sub(D,s['ALL']); B.pop('V'); G=S.P_.G
D0=.0741
for ft,a0 in S.A0.items():
    m,x,_=S.traits(B,a0); js=10**S.spin(B,a0)[0]; U=S.usual(B,a0); b2=S.SIZE['SPIN']*10**(2*U[0])
    # charge mass inside r (round body): Mc = r^2 g_c/G, g_c=a0 g/(a0+g); v law; charge edge where g_c = D0 a0
    M=10**m; L=B['last']; out=[]
    for i in range(len(M)):
        R=np.geomspace(.02*L[i],60*L[i],600); gN=G*M[i]/R**2*(1-np.exp(-(R/(.35*L[i]))**2)); g=.5*(gN+np.sqrt(gN**2+4*a0*gN)); gc=a0*g/(a0+g); Mc=R**2*gc/G; V=np.sqrt(g*R); dm=np.gradient(Mc,R)*np.gradient(R)
        e=np.argmin(abs(gc-D0*a0)+1e30*(R<L[i])); k=R<=L[i]; w=2/3.
        need=(dm*np.sqrt(b2[i])*(R/L[i])*V*R*w)[k].sum()/dm[k].sum(); whole=(dm*V*R*w)[:e+1].sum()/dm[:e+1].sum(); Lam_need=(dm*np.sqrt(b2[i])*(R/L[i])*V*R*w)[k].sum(); out.append((need/js[i], js[i]/whole, R[e], Lam_need/(js[i]*dm[:e+1].sum()), np.sqrt(b2[i])))
    o=np.array(out); lo,hi=x<np.percentile(x,33),x>np.percentile(x,67); q=lambda v:' / '.join('%.2f'%a for a in np.percentile(v,(16,50,84)))
    print(ft,'| spin per mass the charge inside the last ring needs, over the disc\'s own:',q(o[:,0]),'| gas-poor %.2f gas-rich %.2f'%(np.median(o[lo,0]),np.median(o[hi,0])))
    print('   if ALL the charge out to its edge (%s kpc) had the disc\'s spin per mass and turned at one part b of the circular speed: b ='%q(o[:,2]),q(o[:,1]),'; needed b at last ring',q(o[:,4]))
    print('   needed spin in the inner charge as a share of that whole budget:',q(o[:,3]))
print("DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "dsp1_budget.out"), "w").write("\n".join(OUT) + "\n")

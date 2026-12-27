"""Second reader: own arithmetic for section 1 and section 5, and what the authors' own made-up skies say of the scale of U."""
import numpy as np, re, os
G=4.30091e-3; UN=1e6/3.0857e16; A,B=15.3e-3,-11.9e-3; Om=A-B; T=4*A*Om; nu2=4*np.pi*G*.1-2*(A*A-B*B)
print("T %.4e (km/s/pc)^2, nu^2/T %.2f; vertical period %.0f Myr"%(T,nu2/T,2*np.pi/nu2**.5*.978))
for M in (250,480,2200):
    r=(G*M/T)**(1/3); g=G*M/r**2*UN; print("M",M,"rN %.2f pc"%r,[("a0/g %.0f"%(a/g),"boost %.1f"%((1+(1+4*a/g)**.5)/2),"law door %.1f"%(r*(a/g)**.25)) for a in (9.36e-11,11.3e-11)])
gx=(Om*8178)**2/8178*UN; print("outside pull %.3e m/s2"%gx)
def show(name,x,mu,L):
    nu=1/mu; dn=1/(1+L)-1  # K=dln nu/dln gN
    print("%-34s x %.2f along %.3f AQUAL across %.3f stretch %.3f | QUMOND K %.3f across %.3f stretch %.3f"%(name,x,1/mu,1/mu/(1+L)**.5,(1+L)**.5,dn,nu*(1+dn/2),1/(1+dn/2)))
for a in (9.36e-11,11.3e-11):
    x=gx/a; show("simple, a0 %.2e"%a,x,x/(1+x),1/(1+x)); show("standard",x,x/(1+x*x)**.5,1/(1+x*x))
for a in (9.36e-11,1.2e-10):
    x=gx/a; f=lambda y:y/(1-np.exp(-y**.5)); lo,hi=1e-4,50
    for _ in range(80):
        m=(lo+hi)/2; lo,hi=(m,hi) if f(m)<x else (lo,m)
    y=lo; K=-.5*y**.5*np.exp(-y**.5)/(1-np.exp(-y**.5)); show("RAR function of galaxies, a0 %.2e"%a,x,y/x,1/(1+K)-1)
# made-up skies of the authors: U with the sky's own set, and with cb, per truth
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../TID3_does_the_outside_pull_stretch_star_clusters/tid3_skies.out")
R=[]
for l in open(D):
    m=re.match(r"(newton|nb|cb|cr|ab|qb)\S*_\d",l)
    if m: R.append((m[1],{s:{f:float(re.search(r"\b%s K ([+-][\d.]+) \+- [\d.]+, B ([+-][\d.]+) \+- [\d.]+, H ([+-][\d.]+)"%s,l)[i+1]) for i,f in enumerate("KBH")} for s in ("cb","cr","ab","qb")}))
real=dict(cb=(.157,.134,.106),cr=(.182,.142,.121),ab=(.145,.100,.164))
print("\nset fit | Newton skies mean, sd, max | MOND skies mean, sd, min | MOND skies of that very set | real | real above Newton in sd, below MOND in sd | place between the two means")
for s in ("cb","cr","ab"):
    for i,f in enumerate("KBH"):
        N=np.array([r[1][s][f] for r in R if r[0] in("newton","nb")]); M=np.array([r[1][s][f] for r in R if r[0] not in("newton","nb")]); W=np.array([r[1][s][f] for r in R if r[0]==s]); u=real[s][i]
        print(s,f,"| %+.2f %.2f %+.2f | %+.2f %.2f %+.2f | %+.2f (n %d: %+.2f to %+.2f) | %+.2f | %.1f %.1f | %.2f"%(N.mean(),N.std(ddof=1),N.max(),M.mean(),M.std(ddof=1),M.min(),W.mean(),len(W),W.min(),W.max(),u,(u-N.mean())/N.std(ddof=1),(M.mean()-u)/M.std(ddof=1),(u-N.mean())/(M.mean()-N.mean())))

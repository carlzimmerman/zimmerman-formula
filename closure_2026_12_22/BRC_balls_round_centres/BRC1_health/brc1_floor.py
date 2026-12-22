"""BRC1 row R5c: is the energy bounded below? python3 -B brc1_floor.py -> brc1_floor.out
At one ball radius r the law's energy is Sum_p D_p V(M_p) with V <= (2/3) sqrt(G a0) M_p^1.5/r (H never above sqrt(a0 G m)/r, brc1_one.out). So T(r) <= (2/3) sqrt(G a0) M^1.5/r x count,
count = Sum_p D_p (M_p/M)^1.5 <= Sum_p D_p M_p/M, M = all the mass. Is the count bounded whatever the arrangement and however many bodies? lattices, sheets, random, clustered points, and a search."""
from brc1_fast import *
o=Out("brc1_floor"); P=o.P
def count(X,r,M=None,v=1e-8):
    """largest over peaks sets at ball radius r: Sum D M_p/M, Sum D (M_p/M)^1.5, and the largest number of balls (weighted by D) over one body"""
    n=len(X); M=np.ones(n) if M is None else M; s=np.array([r*r/3]); V=np.full(n,v); p=np.array(climb(s,M,X,V,it=150)[0])
    if not len(p): return 0.,0.,0.,0
    g,d,h=jets(p,np.repeat(s,len(p)),M,X,V,2); D=np.sqrt(np.maximum(np.linalg.det(-s[0]*h.sum(1)/g.sum(1)[:,None,None]),0)); q=((p[:,None]-X[None])**2).sum(-1)<r*r; Mp=(q*M).sum(1)/M.sum(); return (D*Mp).sum(),(D*Mp**1.5).sum(),(D[:,None]*q).sum(0).max(),len(p)
rs=np.geomspace(.35,3.5,20); g=lambda n:np.arange(n)-(n-1)/2.
def show(nm,sets):
    b=[]
    for X in sets: c=np.array([count(X,r)[:3] for r in rs]); b.append((len(X),*c.max(0),rs[c[:,0].argmax()]))
    P(f"   {nm}: "+" | ".join(f"{int(n)} bodies: {a:.2f}, {e:.2f}, over one body {w:.2f} (r = {q:.2f})" for n,a,e,w,q in b)); return b
P("== Largest count over all ball radii (spacing 1): Sum D M_p/M, Sum D (M_p/M)^1.5, most balls over one body"); allb=[]
cub=lambda n:np.stack(np.meshgrid(g(n),g(n),g(n),indexing="ij"),-1).reshape(-1,3); bcc=lambda n:np.concatenate([cub(n),cub(n-1)]); fcc=lambda n:(lambda a:a[(np.round(a.sum(1)+1.5*(n-1)).astype(int)%2==0)]/2**.5)(cub(n)); sq=lambda n:np.concatenate([np.stack(np.meshgrid(g(n),g(n),indexing="ij"),-1).reshape(-1,2),np.zeros((n*n,1))],1); row=lambda n:np.stack([g(n),0*g(n),0*g(n)],1)
rng=np.random.default_rng(3); pt=lambda n:rng.uniform(size=(n,3))*n**(1/3)
def clus(n): c=rng.normal(size=(max(n//8,1),3))*n**(1/3)*.7; return c[rng.integers(0,len(c),n)]+rng.normal(size=(n,3))*.35
for nm,s in (("row",[row(n) for n in (2,4,16,64)]),("square sheet",[sq(n) for n in (2,4,8,12)]),("cubic",[cub(n) for n in (2,3,4,5,6)]),("body-centred",[bcc(n) for n in (2,3,4,5)]),("face-centred",[fcc(n) for n in (3,4,5,6)]),("random",[pt(n) for n in (8,30,100,200)]),("clustered",[clus(n) for n in (8,30,100,200)])): allb.append((nm,show(nm,s)))
fr=np.linspace(.5,1.3,161); fine=[]
for nm,X in (("pair",row(2)),("triangle",np.array([[0,0,0],[1,0,0],[.5,.75**.5,0.]])),("square",sq(2)),("tetrahedron",np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])/8**.5)):
    c=np.array([count(X,r)[:3] for r in fr]); fine.append(c[:,0].max()); P(f"   {nm}, fine steps in r: count {c[:,0].max():.2f} at r = {fr[c[:,0].argmax()]:.2f} of the side; with the power 1.5 {c[:,1].max():.2f}; balls over one body {c[:,2].max():.2f}")
P("\n   (a search can only be trusted where it does not fall into one lump, count 1)\n   search for the worst arrangement at ball radius 1 (unequal masses allowed), 5 to 12 bodies, 3 starts of 250 steps each"); ws=0
for n in (5,8,12):
    best=0
    for t in range(3):
        X=rng.normal(size=(n,3))*.45; m=np.ones(n); X[:4]=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])/8**.5*[1.15,1.2,1.25][t]; m[4:]=.05; c=count(X,1.,m)[0]; h=.1
        for i in range(250):
            Y=X+rng.normal(size=X.shape)*h*(rng.uniform(size=(n,1))<.4); q=m*np.exp(rng.normal(size=n)*h*(rng.uniform(size=n)<.3)); e=count(Y,1.,q)[0]
            if e>=c: X,m,c=Y,q,e; h=min(h*1.2,.5)
            else: h=max(h*.97,.01)
        best=max(best,c)
    ws=max(ws,best); P(f"   {n} bodies: {best:.2f}")
top=max([b[1] for _,l in allb for b in l]+fine); over=max(b[3] for _,l in allb for b in l); grow=[l[-1][1]/max(z[1] for z in l[:-1]) for _,l in allb]
o.row("R5c",top<20 and max(grow)<1.25,f"the count stays finite: at most {top:.2f} in the sets, {ws:.2f} in the search, {over:.2f} balls over one body; it does not grow with the number of bodies (largest set over the best smaller one: "+", ".join(f"{a:.2f}" for a in grow)+"). MEASURED, not proved")
G=Gk; M=1e11; k=max(top,ws)
for f in FOOT: a0=AK[f]; P(f"   {f}: floor for 1e11 Msun of ordinary matter, T1 at most {k:.1f} x (2/3) sqrt(G a0) M^1.5 ln(r_max/L) with r_max 1 Mpc, L 30 pc: {k*2/3*np.sqrt(G*a0)*M**1.5*np.log(1e3/.03)/M:.2e} (km/s)^2 per unit mass; one lone lump of 3 kpc has {Fast(1,Gk,a0,mean=(RB,0.),rmax=1000.).value(np.array([M]),np.zeros((1,3)),np.array([9.]),np.zeros(1),False)[0]/M:.2e}")
P("   Splitting M into N lumps lowers M^1.5 to M^1.5/sqrt(N): the law does not reward breaking up. Cold matter only lowers T1. With C less the mean and below it (voids) V gains at most (4 pi/3) G rho_mean r M_b, a tide of the cosmic mean, cut by the centre factor.")
o.end()

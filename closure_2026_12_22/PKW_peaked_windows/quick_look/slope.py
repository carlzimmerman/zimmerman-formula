# window law weighted by f(n), n = dlnM/dlnR of the ball (0: lone mass inside; 2: flat sheet; 3: even medium). Quick look, balls.
from winlib import *
lu=np.linspace(math.log(1e-14),math.log(1e8),6000); uu=np.exp(lu); g=uu*(H(uu)-1.)*uu; K=np.concatenate([[0],np.cumsum(.5*(g[1:]+g[:-1])*np.diff(lu))])+ (2/3)*.75*uu[0]**1.5
KK=lambda u:np.interp(np.log(np.maximum(u,1e-14)),lu,K)
def fams():
    F={"1 (plain)":(lambda n:1.+0*n,lambda n:0*n)}
    for p in (1,2,4): F["1-(n/3)^%d"%p]=(lambda n,p=p:np.where(n<3,1-(np.minimum(n,3)/3)**p,0.),lambda n,p=p:np.where(n<3,-p/3*(np.minimum(n,3)/3)**(p-1),0.))
    for k in (2,3): F["(1-n/3)^%d"%k]=(lambda n,k=k:np.where(n<3,(1-np.minimum(n,3)/3)**k,0.),lambda n,k=k:np.where(n<3,-k/3*(1-np.minimum(n,3)/3)**(k-1),0.))
    return F
class Full:
    """balls touching (r0,0,z0): full sphere of directions"""
    def __init__(s,nR=170,nm=40,nf=28):
        x,w=np.polynomial.legendre.leggauss(nm); s.mu=x; s.wm=w; f,v=np.polynomial.legendre.leggauss(nf); s.ph=(f+1)/2*math.pi; s.wp=v*math.pi/2
        l=np.linspace(math.log(.02),math.log(400),nR); s.R=np.exp(l); s.dl=l[1]-l[0]
    def fields(s,S,T,dT,r0,z0,scale):
        R=(scale*s.R)[:,None,None]; st=np.sqrt(1-s.mu**2)[None,:,None]; px=r0+R*st*np.cos(s.ph); py=R*st*np.sin(s.ph); rho=np.sqrt(px**2+py**2); z=(z0+R*s.mu[None,:,None])*np.ones_like(rho); R=R*np.ones_like(rho)
        a2=R**2-z**2; on=a2>0; a=np.sqrt(np.maximum(a2,1e-12)); M=np.where(on,S.look(T,rho,a),0.); n=np.where(on,S.look(dT,rho,a)/np.maximum(M,1e-30)*R*R/a**2,9.); return R,M,n
def pull(q,S,T,dT,r0,z0,ak,f,df,d,scale):
    """extra pull along direction d ('r' inward or 'z' down)"""
    def pot2(r,z):
        R,M,n=q.fields(S,T,dT,r,z,scale); u=A.G*M/(ak*R*R); W0=ak**2/(math.pi*A.G*R)*KK(u); B=np.where(M>0,W0*df(n)*R/np.maximum(M,1e-30),0.)
        return np.einsum('ijk,j,k->',R**3*B,q.wm,q.wp)*2*q.dl
    R,M,n=q.fields(S,T,dT,r0,z0,scale); u=A.G*M/(ak*R*R); W0=ak**2/(math.pi*A.G*R)*KK(u); Am=np.where(M>0,A.G*M/(math.pi*R**5)*(H(u)-1)*f(n)-W0*df(n)*n/np.maximum(M,1e-30),0.)
    st=np.sqrt(1-q.mu**2)[None,:,None]; nn=st*np.cos(q.ph) if d=='r' else q.mu[None,:,None]
    a=-np.einsum('ijk,j,k->',R**3*Am*nn,q.wm,q.wp)*2*q.dl; e=.04*scale
    a-=((pot2(r0+e,z0)-pot2(r0-e,z0)) if d=='r' else (pot2(r0,z0+e)-pot2(r0,z0-e)))/(2*e); return a
def disc(Md,Rd,Mb=0.,rb=.4,n=230):
    e=np.exp(np.linspace(math.log(.003*Rd),math.log(14*Rd),600)); rm=np.sqrt(e[1:]*e[:-1]); m=np.diff(Md*(1-(1+e/Rd)*np.exp(-e/Rd)))
    if Mb: m=m+np.diff(Mb*(1-1/np.sqrt(1+(e/rb)**2)))       # bulge flattened into the plane: quick look only
    S=Src(.002*Rd,3e3*Rd,n); T=S.disc(rm,m); return S,T,np.gradient(T,S.lx,axis=1)
if __name__=="__main__":
    from scipy.special import iv,kv
    q=Full(); G=A.G; ak=A.a0_kpc(FOOT["canonical"]); F=fams()
    # control: a compact lump gives the law for every f
    S,T,dT=disc(1e10,.02); r0=6.; gN=G*1e10/r0**2
    print("lump, extra pull over the law's:",{k:round(pull(q,S,T,dT,r0,0.,ak,*v,'r',r0)/((Q8.nu(gN/ak)-1)*gN),3) for k,v in F.items()})
    # the Sun: thin disc with 44.3 Msun/pc2 at 8.2 kpc
    Rd=2.6; Md=44.3e6*2*math.pi*Rd**2*math.exp(8.2/Rd); S,T,dT=disc(Md,Rd,1e10)
    print("Milky Way disc %.2e: extra K_z/2piG at 1.1 kpc (allowed: at most about 0.69 of plain):"%Md); base=None
    for k,v in F.items():
        x=pull(q,S,T,dT,8.2,1.1,ak,*v,'z',1.1)/(2*math.pi*G)/1e6; base=base or x; print("   %-12s %.1f  ratio %.2f"%(k,x,x/base))
    for Md,Rd,name in ((3e8,2.,"faint dwarf disc"),(1e10,3.,"middling disc"),(5e10,3.,"bright disc")):
        S,T,dT=disc(Md,Rd); print(name)
        for x in (.5,1.,2.,4.,8.):
            r0=x*Rd; y=r0/2/Rd; gN=2*G*Md/Rd*y*y*(iv(0,y)*kv(0,y)-iv(1,y)*kv(1,y))/r0
            print("   r/Rd %.1f y %.3f log10(pull/law):"%(x,gN/ak),{k:round(math.log10(max(gN+pull(q,S,T,dT,r0,0.,ak,*v,'r',r0),1e-9)/(Q8.nu(gN/ak)*gN)),3) for k,v in F.items()})

"""The slow ripples of the same halo (matter moving, pull and push answering at once), l = 0, 1, 2, 3.
Calm charge: free cold displacement.  Ordinary matter: gas of index 5/3 held by its own pressure in the whole pull.
Signs only: number of ripples growing faster than Gam = negative directions of V + Gam^2 T, V with potentials phi (pull) and eta (push) as extra unknowns.
c_a enters as (1-c_a/2)|grad phi|^2, background solved with the same c_a. Unit of Gam: sqrt(a0/kpc) = 1/(time)."""
from modes import *
from p6_exact_round import inertia
def count(h,l,gams,n=140,nout=50,hold=False,Gam=5/3):
    r=h.grid(n,rmin=0.05); k0=len(r)-1; ke=int(np.argmin(abs(r-h.re))); r=np.concatenate([r,np.geomspace(h.r0,30*h.r0,nout+1)[1:]])
    N=len(r)-1; lo,hi=r[:-1],r[1:]; d=hi-lo; m=0.5*(lo+hi); LL=l*(l+1); i=np.arange(N)
    rb=h.rho_b(m)/m**2; rc=np.where(m<h.re,h.rho_c(m)/m**2,0)
    fr=np.geomspace(1e-4,r[-1]*50,200001); pf=cumulative(h,fr); p=np.interp(m,fr,pf)
    slope=-(1/m+3/(m+h.b)); cs2=-h.g(m)/h.a0/slope          # dp/d rho = -g/(dln rho/dr)
    Dp=h.Dp(m); E=h.E(m); Kt=np.where(E>0,h.D(m)/np.maximum(E,1e-300),0)
    # unknowns: phi nodes 0..N ; eta nodes 0..k0-1 ; xr (calm) nodes 1..ke ; xh cells <ke ; cr nodes 1..N-1 ; ch cells
    st=0 if l==0 else 1
    ip=lambda nd: nd-st; nphi=N+1-st; ieta=lambda nd: nphi+nd-st; neta=k0-st
    o1=nphi+neta; ix=lambda nd:o1+nd-1; o2=o1+ke; ih=o2; o3=o2+(ke if l else 0)
    ic=lambda nd:o3+nd-1; o4=o3+N-1; o5=o4+(N if l else 0); tot=o5 if not hold else o3
    V=np.zeros((o5,o5)); T=np.zeros((o5,o5))
    def add(M,I,J,v): np.add.at(M,(I,J),v/2); np.add.at(M,(J,I),v/2)
    for a,sa in ((0,-1),(1,1)):
        na=i+a
        for b,sb in ((0,-1),(1,1)):
            nb=i+b; g3=np.where(a==b,1/3,1/6)
            ok=(na>=st)&(nb>=st); c_=i[ok]
            np.add.at(V,(ip(na[ok]),ip(nb[ok])),h.kc*0.5*((hi**3-lo**3)/3*sa*sb/d**2+LL*d*g3)[c_])
            ok=(na>=st)&(nb>=st)&(na<k0)&(nb<k0); c_=i[ok]
            np.add.at(V,(ieta(na[ok]),ieta(nb[ok])),-0.5*(Dp*(hi**3-lo**3)/3*sa*sb/d**2+Kt*LL*d*g3)[c_])
            # displacement x phi : rho xi.grad(phi)
            for (rho,idx,top,bot,ihh) in ((rc,ix,ke,1,ih),(rb,ic,N-1,1,o4)):
                ok=(na>=bot)&(na<=top)&(i<(ke if rho is rc else N)); 
                ok1=ok&(nb>=st); c_=i[ok1]; add(V,idx(na[ok1]),ip(nb[ok1]),(rho*m*m*0.5*sb)[c_])
                if rho is rc:
                    ok1=ok&(nb>=st)&(nb<k0); c_=i[ok1]; add(V,idx(na[ok1]),ieta(nb[ok1]),(rho*m*m*0.5*sb)[c_])
                ok1=ok&(nb>=bot)&(nb<=top); c_=i[ok1]; np.add.at(T,(idx(na[ok1]),idx(nb[ok1])),0.5*(rho*m*m*d*g3)[c_])
        if l:
            for (rho,base,top) in ((rc,ih,ke),(rb,o4,N)):
                ok=(i<top)&(na>=st); c_=i[ok]; add(V,base+c_,ip(na[ok]),(rho*LL*m*d*0.5)[c_])
                if rho is rc:
                    ok=(i<top)&(na>=st)&(na<k0); c_=i[ok]; add(V,base+c_,ieta(na[ok]),(rho*LL*m*d*0.5)[c_])
    V[ip(N),ip(N)]+=h.kc*0.5*(l+1)*r[-1]      # the pull outside the grid
    if l:
        np.add.at(T,(ih+i[:ke],ih+i[:ke]),0.5*(rc*LL*m*m*d)[:ke]); np.add.at(T,(o4+i,o4+i),0.5*rb*LL*m*m*d)
    # gas: 1/2 [rho cs2 (div+chi_r dln rho)^2 + (Gam p - rho cs2) div^2]
    rows=[]
    R=np.zeros((N,o5)); 
    for a,sa in ((0,-1),(1,1)):
        na=i+a; ok=(na>=1)&(na<=N-1); R[i[ok],ic(na[ok])]+=(sa/d+1/m)[ok]
    S=np.zeros((N,o5))
    for a in (0,1):
        na=i+a; ok=(na>=1)&(na<=N-1); S[i[ok],ic(na[ok])]+=0.5*slope[ok]
    if l: R[i,o4+i]-=LL/m
    w1=0.5*rb*cs2*m*m*d; w2=0.5*(Gam*p-rb*cs2)*m*m*d
    V+=(R+S).T@(w1[:,None]*(R+S))+R.T@(w2[:,None]*R)
    V=V[:tot,:tot];T=T[:tot,:tot]
    return [inertia(V+g*g*T)[1]-neta for g in gams],(rb*cs2/p).max()
def cumulative(h,fr):
    from scipy.integrate import cumulative_trapezoid
    f=h.rho_b(fr)/fr**2*h.g(fr)/h.a0; return cumulative_trapezoid(f[::-1],-fr[::-1],initial=0)[::-1]
def fastest(h,l,n,nout,**k):
    if count(h,l,(1e-6,),n,nout,**k)[0][0]==0: return 0.0
    lo,hi=1e-6,1e2
    for _ in range(26):
        g=np.sqrt(lo*hi)
        if count(h,l,(g,),n,nout,**k)[0][0]>0: lo=g
        else: hi=g
    return lo
if __name__=='__main__':
    print("growing ripples: fastest rate (0 = none faster than 1e-6), in units sqrt(a0/kpc); left to right finer grids")
    for foot,a0 in FOOT.items():
        for ca in (0.0,0.5,1.5):
            h=Halo(a0,ca=ca); u=np.sqrt(a0/KPC)*YR
            f0=np.sqrt(float(h.rho_c(20.)/400.))
            print(f"\n{foot}, c_a={ca}: r_e={h.re:.1f} kpc; unit {u:.3e}/yr; sqrt(4 pi G rho_c) at 20 kpc = {f0:.3f} units")
            for l in (0,1,2,3):
                grids=((60,25),(120,50),(240,100)) if ca else ((60,25),(120,50),(240,100),(480,150))
                mv=[fastest(h,l,*g) for g in grids]; hd=[fastest(h,l,*g,hold=True) for g in grids]
                print(f"   l={l}: everything moves {[f'{x:.2e}' for x in mv]}   ordinary matter held {[f'{x:.2e}' for x in hd]}")
        print("   largest local index dln p/dln rho of ordinary matter:",round(float(count(h,0,(1.,),60,25)[1]),3),"(below 5/3: no overturning)")

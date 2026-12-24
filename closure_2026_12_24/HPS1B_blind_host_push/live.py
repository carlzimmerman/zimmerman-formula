"""row (e): one box, one density, one gravity, one push; the host's charge is bits too (change against its rest state), at rest at the start."""
from hps1b import *
import json
def live(sat,foot,N=63,Tcap=.4,nosat=False,box=5.,free=True,dtf=.05,verbose=0,kind='H'):
    H=Host(foot); a0=A0[foot]; b=body(foot,sat['Rh'],sat['sig'],sat['Ms'],kind); Rh=sat['Rh']
    t,X,V=orbit(H,sat['x'],sat['v'],10/GYR,back=True,stop=True); T=t[-1]; W=max(box*b.re,8*Rh); rr=np.linalg.norm(X,axis=1)
    i=len(t)-1
    while rr[i]>H.edge-W: i-=1       # box wholly inside the edge
    T=t[i]; x0,v0=X[i].copy(),V[i].copy()
    m=Mesh(N,W,a0); xc,mc=charge(b,40000); xs,vs=stars(b,4000); xc=np.ascontiguousarray(xc+x0); xs=np.ascontiguousarray(xs+x0); vc=np.zeros_like(xc)+v0; vs=np.ascontiguousarray(vs+v0)
    if nosat: mc=mc*0; b.GMb=0
    xb=x0.copy(); vb=v0.copy(); off=stars(b,200,9)[0]; off-=off.mean(0); b2=b.a**2
    g1=(np.arange(m.C)+.5)*m.h-W/2; Q=np.array(np.meshgrid(g1,g1,g1,indexing='ij')).reshape(3,-1).T+xb; Q=np.ascontiguousarray(Q); xh=Q.copy(); vh=np.zeros_like(xh); sp=m.h**3
    rhoh=lambda x:np.interp(np.sqrt((x**2).sum(1)),H.r,H.rho); mh=rhoh(Q)*sp
    gn=np.arange(m.M)*m.h-W/2; NX=np.array(np.meshgrid(gn,gn,gn,indexing='ij'))
    phi=lambda r:np.interp(r,H.r,H.phi)
    dt=dtf*np.sqrt(b.a/np.interp(b.a,b.r,b.g)); n=int(min(T,Tcap/GYR)/dt); xo,vo=x0.copy(),v0.copy()
    he=-H.acc(xb)/a0; e=np.linalg.norm(he)
    for k in range(3): m.q[k]=he[k]; m.lam[k]=he[k]/e*Dof(e)
    m.fresh=False; first=[1]; cin=max((((xc-xb)**2).sum(1)<Rh**2).sum(),1)
    def forces():
        o=np.ascontiguousarray(xb-W/2); RN=np.sqrt(sum((NX[k]+xb[k])**2 for k in range(3))); base=np.interp(RN,H.r,H.rho).astype(f4); rho=base
        if free: A,_=m.dep(xh,mh,o); B,_=m.dep(Q,mh,o); rho=base+(A-B)
        rho,ins=m.dep(xc,mc,o,rho.copy()); Mi=mc[ins].sum(); ci=xc[ins].mean(0)-xb if ins.any() else np.zeros(3); he=-H.acc(xb)/a0
        pw=phi(RN[m.wl]); g=m.grav(rho,pw+(m.phiwall(Mi,ci) if Mi>0 else 0))
        h=m.push(rho,-pw/a0+(m.ywall(Mi,ci,he) if Mi>0 else 0),np.zeros(3),tol=1e-3,itmax=300 if first[0] else 40,itmin=60 if first[0] else 2); first[0]=0
        g=m.nodes(g); gh=g+m.nodes(h)*f4(a0)
        ac,_=m.gath(gh,xc,o); ah,ih=m.gath(gh,xh,o); as_,i2=m.gath(g,xs,o); xo_=np.ascontiguousarray(xb+off); ab,_=m.gath(g,xo_,o)
        for x,a in((xc,ac),(xh,ah),(xs,as_)): plum(x,a,xb,b.GMb,b2)
        ah[~ih]=0
        if (~i2).any(): z=np.ascontiguousarray(xs[~i2]); a=np.zeros_like(z); H.add(z,a); plum(z,a,xb,b.GMb,b2); (plum(z,a,xb+ci,G*Mi,1e-4*W*W) if Mi>0 else 0); as_[~i2]=a
        return ac,ah,as_,ab.mean(0)
    ac,ah,as_,ab=forces(); ao=H.acc(xo); hist=[]
    for k in range(n):
        vc+=.5*dt*ac; vs+=.5*dt*as_; vb=vb+.5*dt*ab; vo=vo+.5*dt*ao; xc+=dt*vc; xs+=dt*vs; xb=xb+dt*vb; xo=xo+dt*vo
        if free: vh+=.5*dt*ah; xh+=dt*vh
        s=np.rint((Q-xb)/W); j=np.abs(s).sum(1)>0
        if j.any(): Q[j]-=s[j]*W; xh[j]=Q[j]; vh[j]=0; mh[j]=rhoh(Q[j])*sp
        ac,ah,as_,ab=forces(); ao=H.acc(xo); vc+=.5*dt*ac; vs+=.5*dt*as_; vb=vb+.5*dt*ab; vo=vo+.5*dt*ao
        if free: vh+=.5*dt*ah
        if k%8==0 or k==n-1:
            c,R,S=readout(xs,vs,Rh); r2=((xc-c)**2).sum(1); vcm=vc.mean(0)-v0; sc=np.linalg.norm(xc.mean(0)-xo)
            q=dict(t=(k+1)*dt*GYR,size=R/Rh,spread=S/sat['sig'],left=float((r2<b.re**2).mean()),leftRh=float((r2<Rh**2).sum()/cin),place=float(np.linalg.norm(c-xo)),charge_off=float(sc),dv_charge=float(np.linalg.norm(vcm)),dv_orbit=float(np.linalg.norm(vo-v0)),host_moved=float(np.sqrt(((xh-Q)**2).sum(1)).max()),host_v=float(np.sqrt((vh**2).sum(1)).max()),it=m.it)
            hist.append(q)
            if verbose and k%(8*verbose)==0: print(' '.join(f'{a} {v:.3g}' for a,v in q.items()),flush=True)
            if not nosat and q['left']<.02: break
    return hist
if __name__=='__main__':
    nm,foot,mode=sys.argv[1:4]; S={s['name']:s for s in satellites()}
    N=int(sys.argv[4]) if len(sys.argv)>4 else 63
    h=live(S[nm],foot,nosat=mode=='nosat',free=mode!='held',N=N,Tcap=.05 if mode=='nosat' else .4,verbose=2)
    print('END',nm,foot,mode,N,' '.join(f'{a} {v:.4g}' for a,v in h[-1].items()))

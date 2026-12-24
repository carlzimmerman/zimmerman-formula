from lib import *
s,foot=sys.argv[1:3]; H.models(); rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 1); c=cat(s); N=3_000_000
M=rng.choice(c["M1_msun"]+c["M2_msun"],N); G,MS,KA=H.G,H.MSUN,H.KAU
al=1.6; x=rng.random(N); a=(1+x*(60**(1-al)-1))**(1/(1-al)); e=np.minimum(np.sqrt(rng.random(N)),.995); a0=H.FOOT[foot]; yE=wbp.y_extN(a0); dl=W.FLOOR[foot]-1
r0=np.sqrt(G*M*MS/a0/yE)/(a*KA)
uu=rng.random(N); ph=rng.uniform(0,2*np.pi,(2,N)); ci=rng.uniform(-1,1,N); si=np.sqrt(1-ci**2)
# isotropic velocity dirn about r: use orbital plane orientation: r at angle ph0 in plane, plane tilt ci
def go(kind):
    if kind in("N","F"): d=0*r0
    else: d=dl
    Psi=lambda q:-1/q+(2*d+d*d/2)/r0*np.arctan(q/r0)-d*d*q/2/(q*q+r0*r0); g=lambda q:1+d*q*q/(q*q+r0*r0)
    if kind!="B": rp,ra=1-e,1+e; L2=2*(Psi(ra)-Psi(rp))/(1/rp**2-1/ra**2); L2=np.where(e<1e-3,g(1)**2,L2)
    else:
        L2=(1-e*e)*g(1.0)**2; En=g(1.0)**2/2+Psi(np.ones(N)); F=lambda q:2*(En-Psi(q))-L2/q**2
        lo,hi=np.full(N,1e-4),np.ones(N)
        for _ in range(40): m=(lo+hi)/2; k=F(m)>0; hi=np.where(k,m,hi); lo=np.where(k,lo,m)
        rp=(lo+hi)/2; lo,hi=np.ones(N),np.full(N,2.5)
        for _ in range(40): m=(lo+hi)/2; k=F(m)>0; lo=np.where(k,m,lo); hi=np.where(k,hi,m)
        ra=(lo+hi)/2
    En=Psi(ra)+L2/ra**2/2; vr2=lambda q:np.maximum(2*(En-Psi(q))-L2/q**2,1e-12); rm,dd=(ra+rp)/2,(ra-rp)/2
    n=48; eta=(np.arange(n)+.5)*np.pi/n; T=np.zeros((n+1,N),np.float32)
    for i,h in enumerate(eta): T[i+1]=T[i]+dd*np.sin(h)/np.sqrt(vr2(rm-dd*np.cos(h)))
    t=uu*T[-1]; k=np.clip((T<=t).sum(0)-1,0,n-1); j=np.arange(N); h=(k+(t-T[k,j])/np.maximum(T[k+1,j]-T[k,j],1e-12))*np.pi/n; r=rm-dd*np.cos(h); vr=np.sqrt(vr2(r))*np.where(ph[1]>np.pi,1,-1); vt=np.sqrt(L2)/r
    if kind=="F": gf=1+dl*r*r/(r*r+r0*r0); vr=vr*gf; vt=vt*gf
    p=ph[0]; X_,Y_=r*np.cos(p),r*np.sin(p)*ci; vx,vy=vr*np.cos(p)-vt*np.sin(p),(vr*np.sin(p)+vt*np.cos(p))*ci; u=np.hypot(X_,Y_); sk=u*a; vv=np.hypot(vx,vy)*np.sqrt(u); gN=G*M*MS/(sk*KA)**2; ok=(sk>2)&(sk<30)&(vv>1e-4); return gN[ok],vv[ok]
o={}; 
for kind in "NFAB":
    gN,v=go(kind); z=np.digitize(gN,X.ZG)-1; md=[np.median(v[z==b]) for b in range(2,8)]; o[kind]=md; m=300000
    gs=[H.gamma_fit(gN[i*m:(i+1)*m],v[i*m:(i+1)*m],foot,np.random.default_rng(i))[::2] for i in range(min(4,len(v)//m))]
    print(s,foot,dict(N="Newton",F="factor (as the skies)",A="orbit, same peri/apo",B="orbit, same L/Lcirc")[kind],"median/Newton",np.round(np.array(md)/o["N"],3),"rms/..",np.round([np.sqrt((v[z==b]**2).mean()) for b in range(2,8)],3),"gamma, kappa",np.round(np.mean(gs,0),4),flush=True)

"""SYN22 A1, a stricter look asked for after the frozen test had passed: the frozen test zooms in on the largest change, which is a smooth place. Here the place where a peak is born is found first and looked at itself.
python3 -B syn22_birth.py frozen | triangle -> parts/birth_*.json, printed. G = M = 1, ball width 0.2. No data; no footing enters. kappa = 1/2 FITTED."""
import sys,json; arg=sys.argv[1]
import numpy as np, syn22_few as F, syn20_lib as B0
if arg=="frozen":                                             # two balls: body 1 comes in along the path of case k; where does its own peak appear, and how does the force change there
    w=.2; out=[]
    for r,o,a in ((1.,1,1.),(.5,1,1.),(.1,1,1.),(.5,0,1.),(.5,1,.01)):
        for L in (0.,.3):
            B=F.Bodies([1.,r],[w*w]*2,[0,1],1.,a,L,far=30.); f=lambda x:B.solve(np.array([[0,0,0],[x,o*w,0]],float)); e=lambda x:f(x)[2][1]; x=np.linspace(3.,.02,60); E=np.array([e(q) for q in x]); low=E.min(); dead=E<=low+1e-9
            if not dead.any() or dead.all(): out.append(dict(case=(r,o,a),L=L,note="peak never dies on the path")); print(out[-1]); continue
            i=int(np.argmax(dead)); hi,lo=x[i-1],x[i]
            for _ in range(40):
                m=(hi+lo)/2
                if e(m)<=low+1e-9: lo=m
                else: hi=m
            g=lambda q:f(q)[1][1]; top=max(abs(g(q)).max() for q in x[::4]); h=np.array([.1,.03,.01,.003,.001,3e-4,1e-4]); up=np.array([abs(g(hi+q)-g(hi+q/2)).max() for q in h])/top; dn=np.array([abs(g(lo-q)-g(lo-q/2)).max() for q in h])/top; p=[float(np.polyfit(np.log(h[2:]),np.log(np.maximum(z[2:],1e-15)),1)[0]) for z in (up,dn)]
            out.append(dict(case=(r,o,a),L=L,place=float(hi),power_outside=p[0],power_inside=p[1],step=float(abs(g(hi+1e-6)-g(lo-1e-6)).max()/top),changes=up.tolist())); print({k:v for k,v in out[-1].items() if k!="changes"},flush=True)
    json.dump(out,open(F.HERE+"/parts/birth_frozen.json","w"))
if arg=="triangle":                                           # three equal balls near a triangle: blurring makes a fourth peak in the middle that no ball owns
    w,a0=.05,1.; S=B0.table(1); Ef=lambda u:np.exp(S(np.log(u))); T0=np.array([[1,0],[-.5,np.sqrt(3)/2],[-.5,-np.sqrt(3)/2]])
    def modes(X,s):
        """all maxima in the plane of the balls for each size s: place by Newton steps from a net of starts; returns the sum of F*D and their number"""
        v=w*w+s; n=len(s); g=np.linspace(-.3,.3,4); q=np.concatenate([X,np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2)]); p=np.broadcast_to(q,(n,len(q),2)).copy(); vv=v[:,None,None]
        def terms(p): b=p[:,:,None,:]-X[None,None]; e=np.exp(-(b*b).sum(-1)/2/vv)/(2*np.pi*vv)**1.5; r=e.sum(2); G=-(e[...,None]*b).sum(2)/vv; H=(e[...,None,None]*(b[...,None]*b[...,None,:])).sum(2)/vv[...,None]**2-(r/v[:,None])[...,None,None]*np.eye(2); return r,G,H
        for it in range(60):
            r,G,H=terms(p); ms=p*0+(vv*G/r[...,None])                              # mean shift, always uphill
            if it>35: d=np.linalg.det(H); ok=(d>0)&(H[...,0,0]<0); Hs=np.where(ok[...,None,None],H,-np.eye(2)); nw=-np.linalg.solve(Hs,G[...,None])[...,0]; sm=(np.sqrt((nw**2).sum(-1))<.2*np.sqrt(v)[:,None])&ok; ms=np.where(sm[...,None],nw,ms)
            p=p+ms
        r,G,H=terms(p); good=(np.linalg.det(H)>0)&(H[...,0,0]<0)&(np.sqrt((G**2).sum(-1))*np.sqrt(v)[:,None]/r<1e-9); tot=np.zeros(n); num=np.zeros(n,int)
        d=np.sqrt(((p[:,:,None]-p[:,None])**2).sum(-1)); same=(d<1e-6*np.sqrt(v)[:,None,None])&good[:,None,:]; first=good&(np.argmax(same,2)==np.arange(p.shape[1])[None]); D=(s**3/v)[:,None]*np.linalg.det(H)/r**2; W=r*r*s[:,None]**1.5*Ef(r*np.sqrt(s)[:,None]/a0)*D; tot=np.where(first,W,0).sum(1); num=first.sum(1)
        return tot,num
    dirn=np.array([[1.,.3],[-.2,.1],[0,0]]); grid=np.concatenate([np.linspace(.40,.545,146),np.arange(.5455,.5900,1e-5),np.linspace(.591,.66,70)])-w*w; xg,wt=np.polynomial.legendre.leggauss(24)          # sizes (as s + w^2), close together where the number of peaks changes
    def U(t):
        """energy in this window of sizes with ball 0 pulled out of shape by t, split at every size where the number of peaks changes; and those sizes"""
        X=T0+t*dirn; c=np.concatenate([modes(X,g)[1] for g in np.array_split(grid,12)]); J=np.flatnonzero(np.diff(c)); A,B_=grid[J].copy(),grid[J+1].copy(); ca=c[J]
        for _ in range(30): m=(A+B_)/2; L=modes(X,m)[1]==ca; A=np.where(L,m,A); B_=np.where(L,B_,m)
        cut=[grid[0]]+list((A+B_)/2)+[grid[-1]]; q=np.concatenate([(a+b)/2+(b-a)/2*np.sin(xg*np.pi/2) for a,b in zip(cut[:-1],cut[1:])]); k=np.concatenate([wt*np.pi/2*(b-a)/2*np.cos(xg*np.pi/2) for a,b in zip(cut[:-1],cut[1:])]); return -float((modes(X,q)[0]*k).sum()),[(round(float(z+w*w),6),int(c[j]),int(c[j+1])) for z,j in zip(cut[1:-1],J)]
    i,n=int(sys.argv[2]),int(sys.argv[3]); T=np.arange(.0500,.0581,.0005)[i::n]; R=[]
    for t in T: u,z=U(t); R.append((float(t),u,z)); print(f"{t:.4f} {u:.12f}",z,flush=True)
    json.dump(R,open(f"{F.HERE}/parts/birth_triangle_{i}.json","w"))
if arg=="show":
    import glob; O=open(F.HERE+"/syn22_birth.out","w"); p=lambda t:(print(t),print(t,file=O)); p("SYN22 A1, the stricter look (not in the frozen rules): the force at the very place where a peak is born")
    for o in json.load(open(F.HERE+"/parts/birth_frozen.json")): p(f"   two balls, mass ratio {o['case'][0]}, closest pass {o['case'][1]} widths, a0 {o['case'][2]}, size cut {o['L']}: born at distance {o['place']:.4f}; change of force falls as step^{o['power_outside']:.2f} on the near side of birth, step^{o['power_inside']:.2f} on the other; step across 2e-6: {o['step']:.0e} of the largest force")
    R=sorted(sum([json.load(open(f)) for f in glob.glob(F.HERE+"/parts/birth_triangle_*.json")],[])); t=np.array([r[0] for r in R]); u=np.array([r[1] for r in R]); f=-np.diff(u)/np.diff(t); p("   three equal balls in a bent triangle: an extra peak that no ball owns lives in a narrow band of sizes, which closes as the triangle is bent further"); 
    for i,r in enumerate(R): e=[z for z in r[2] if z[0]>.569]; b=e[1][0]-e[0][0] if len(e)>=3 else 0.; p(f"      bent by {r[0]:.4f}: band {b:.6f}; force along the bend to the next row {f[i] if i<len(f) else np.nan:.7f}; its change {f[i+1]-f[i] if i<len(f)-1 else np.nan:+.1e}")

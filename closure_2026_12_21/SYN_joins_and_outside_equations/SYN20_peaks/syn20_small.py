"""SYN20 P5 to P9: the Sun, star clusters, dwarfs, planets and the clouds in our own disc.
python3 -B syn20_small.py test                     -> syn20_small_test.out (known answers, no data)
python3 -B syn20_small.py sun                      -> syn20_sun.out (P5, RKZ2's four rows)
python3 -B syn20_small.py clusters <canonical|alt> -> parts ; floors -> syn20_floors.json (P6, D10's likelihood) ; dwarfs <tag> <Lc> <La> -> parts (P7, RB2's classes)
python3 -B syn20_small.py planets | clouds         -> syn20_planets.out (P8), syn20_clouds.out (P9, k03's estimator and mocks)
Sizes sqrt(s) below L carry no law. Information only; kappa = 1/2 and L* FITTED; footings never pooled."""
import os,sys,json,math
import numpy as np
from syn20_lib import HERE,REPO,E_n,one_peak,round_peak,law,xlaw,weights
SC=os.environ.get("SYN20_SCRATCH","/tmp"); arg=sys.argv[1:]; sys.argv=sys.argv[:1]; S18=HERE+"/../SYN18_action_without_outside_pull"; FT=("canonical","alt"); BAD=0; O=None
def out(name): globals()["O"]=open(HERE+"/"+name,"w")
def P(t): print(t,flush=True); print(t,file=O,flush=True)
def ck(ok,t):
    global BAD; BAD+=not ok; P(("PASS " if ok else "FAIL ")+t)
def tri(x): d=np.gradient(x); d[0]=(x[1]-x[0])/2; d[-1]=(x[-1]-x[-2])/2; return d
# ---- any axisymmetric density: what the blur sees at the centre
def centre(rho,s,Rm=60.,zm=15.,n=700,m=700):
    X=np.concatenate([[0],np.geomspace(1e-4,Rm,n)]); Z=np.concatenate([[0],np.geomspace(1e-4,zm,m)]); XX,ZZ=np.meshgrid(np.maximum(X,1e-5),Z,indexing="ij"); r=rho(XX,ZZ); r=np.where(np.isfinite(r),r,0.); wx=2*np.pi*X*tri(X); wz=2*tri(Z)
    a=X[:,None]**2/2/s; ga=np.exp(-a)*wx[:,None]; b=Z[:,None]**2/s; gb=np.exp(-b/2)*wz[:,None]; v=r@gb; c=(2*np.pi*s)**-1.5; r0=(ga*v).sum(0)*c; return r0,(ga*(1-a)*v).sum(0)*c/r0,(ga*(r@(gb*(1-b)))).sum(0)*c/r0
# ---- round bodies: Plummer ball, scale 1, g_N/a0 = y at the scale (G = a0 = 1)
_r=np.geomspace(1e-4,1e5,6000); _s=np.exp(np.arange(np.log(5e-7),np.log(1e14),.06)); _w=4*np.pi*_r**2*_r*np.log(_r[1]/_r[0])*3/4/np.pi*(1+_r*_r)**-2.5
_q=_r[:,None]**2/2/_s; _e=np.exp(-_q)*_w[:,None]; _c=(2*np.pi*_s)**-1.5; PR=_e.sum(0)*_c; PC1=(_e*(1-_q/1.5)).sum(0)*_c/PR; RG=np.geomspace(.01,1e4,200); newton=lambda r,y:y*r/(1+r*r)**1.5
def total(form,y,lcut): return RG,newton(RG,y)+round_peak(RG,_s,y*PR,PC1,1.,1.,int(form),lcut)
def small():
    os.environ["SYN18_SCRATCH"]=SC; sys.path.insert(0,S18); import syn18_small as M; M.SC=SC; M.total=total; M._R.append(type("o",(),{"r":RG})()); return M
# ---- a ball of uniform density in an even layer: extra virial over Newton's
_x,_wx=np.polynomial.legendre.leggauss(12)
def cloud_boost(M,R,sig,h,G,a0,L,p=1):
    """M [Msun], R [kpc]; the layer: surface densities sig [Msun/kpc^2] and Gaussian heights h [kpc]"""
    from scipy.special import gammainc
    s=np.exp(np.arange(np.log(max(R/40,L*.9)**2),np.log(1e6*max(R,L)**2),.08)); x=R*R/2/s; r0=3*M/(4*np.pi*R**3); b=r0*gammainc(1.5,x); bk=M*(2*np.pi*s)**-1.5*np.exp(-x); lay=[(S/np.sqrt(2*np.pi*(H*H+s)),s/(H*H+s)) for S,H in zip(sig,h)]; rho=b+sum(l for l,_ in lay); cR=bk/rho; cz=(bk+sum(l*k for l,k in lay))/rho
    f=(_x+1)/2; ra,mu=[q.ravel() for q in np.meshgrid(R*f,f,indexing="ij")]; w=np.outer(_wx/2,_wx/2).ravel()*(ra/R)**2; X,Z=ra*np.sqrt(1-mu*mu),ra*mu; gR,gz=one_peak(X,Z,s,rho,cR,cz,G,a0,p,L); return 1+(w*(X*gR+Z*gz)).sum()/(w*(4*np.pi/3*G*r0*ra**2)).sum()
if __name__=="__main__" and arg[0]=="test":
    out("syn20_small_test.out"); g=newton(RG,1.)
    for y in (1e-2,1.,1e2): m=(RG>max(60,3*y**.5))&(RG<2e3); x=total("1",y,0.)[1]-newton(RG,y); ck(abs(x/xlaw(newton(RG,y))-1)[m].max()<4e-3,f"far outside a Plummer ball of g_N/a0 = {y:g}: the law, largest error {abs(x/xlaw(newton(RG,y))-1)[m].max():.1e}")
    P("     Plummer ball, no cut: total pull over the round relation's at r = .1 .3 1 3 10 30");
    for y in (.01,1.,100.): a=total("1",y,0.)[1]/law(newton(RG,y)); P(f"        y {y:6g}: "+" ".join(f"{np.interp(np.log(q),np.log(RG),a):.4f}" for q in (.1,.3,1,3,10,30)))
    s=np.exp(np.arange(np.log(1e-3),np.log(1e9),.05)); q=lambda R,z:np.exp(-R-z/.15)/(.3*np.pi); a=centre(q,s,40.,6.); import syn20_discs as D; T=D.disc(lambda S:np.exp(-S)/np.pi,[],40.,"exp",.15,s); e=max(abs(a[0]/T[0]-1).max(),abs(a[1]-T[1]/T[0]).max(),abs(a[2]-T[2]/T[0]).max()); ck(e<2e-3,f"the blur's centre from a density map agrees with the disc program within {e:.1e}")
    # pull toward the plane off the plane: against the energy of an added pair of rings
    r=a[0]; f=one_peak([3.24],[.44],s,*a,1.,1.)[1][0]; ds=s*.05; U=lambda c:-(ds*c[0]**2*s**1.5*E_n(c[0]*np.sqrt(s),1)[0]*np.maximum(c[1]/c[0],0)**2*np.maximum(c[2]/c[0],0)).sum(); rg=lambda Z:np.array([1+0*s,1-3.24**2/2/s,1-Z*Z/s])*np.exp(-(3.24**2+Z*Z)/2/s)*(2*np.pi*s)**-1.5; B=np.array([r,r*a[1],r*a[2]]); m=1e-6; d=1e-3; e=(U(B+m*rg(.44+d))-U(B-m*rg(.44+d))-U(B+m*rg(.44-d))+U(B-m*rg(.44-d)))/(4*m*d); ck(abs(f/e-1)<2e-3,f"pull toward the plane above it is the slope of the energy, {f:.6f} against {e:.6f}")
    G=1.; b=[cloud_boost(m,1.,[0.],[1.],1.,1.,0.) for m in (1e-4,1e-2,1.,100.)]; n=[1+(lambda r,w:(w*r*xlaw(m*r)).sum()/(w*r*m*r).sum())((_x+1)/2,_wx/2*((_x+1)/2)**2) for m in (1e-4,1e-2,1.,100.)]; P("     a lone uniform ball, virial boost for g_N/a0 = 1e-4 .01 1 100: "+" ".join(f"{v:.3f}" for v in b)+" ; round relation: "+" ".join(f"{v:.3f}" for v in n)); ck(all(abs((u-1)/(v-1)-1)<.25 for u,v in zip(b,n)),"a lone cloud gets the round relation's boost within 25 per cent of the extra")
    z=[cloud_boost(.01,1.,[S],[1.],1.,1.,0.) for S in (0.,.003,.03,.3,3.)]; P("     the same ball (g_N/a0 = .01, its own surface density .0032) in layers of surface density 0, .003, .03, .3, 3: "+" ".join(f"{v:.3f}" for v in z)); ck(z[-1]-1<.05*(z[0]-1),"a cloud drowned in a heavy layer keeps under 5 per cent of its extra pull")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD>0)
def rk():
    os.environ.setdefault("SYN18_SCRATCH","/tmp"); sys.path.insert(0,S18); import syn18_mw as W; G=W.rkz2(); return G,[G["A0_SI"][f]/G["ACC"] for f in G["FOOT"]]
if __name__=="__main__" and arg[0]=="sun":
    out("syn20_sun.out"); G,a0=rk(); u=G["KZ_UNIT"]/G["ACC"]; res={}; P(f"SYN20 P5. Pull toward the plane at the Sun, 1.1 kpc up [Msun/pc^2 over 2 pi G]; measured 66.4 +- 2.2; footings {tuple(G['FOOT'])}")
    s=np.exp(np.arange(np.log(1e-3),np.log(1e8),.05))
    for w,tag in G["ROWS"]:
        rho,_=G["FB"].census_density(tag); T=G["F"][f"N__{tag}"]; N=-float(T["iz"](np.array([[G["R0"],1.1]]))[0])/G["ACC"]/u; c=centre(rho,s); c2=centre(rho,s,60.,15.,1400,1400); o=[]
        for p in (1,0):
            for a in a0: x=one_peak([G["R0"]],[1.1],s,*c,G["G"],a,p)[1][0]/u; y=one_peak([G["R0"]],[1.1],s,*c2,G["G"],a,p)[1][0]/u; o.append((N+x,(N+x-66.4)/2.2,x,abs(y-x)))
        res[tag]=dict(newton=N,power1=[q[0] for q in o[:2]],power0=[q[0] for q in o[2:]]); P(f"   {w:13s} Newton {N:.1f} ; THIS LAW {o[0][0]:.1f} / {o[1][0]:.1f}, errors {o[0][1]:+.1f} / {o[1][1]:+.1f} ; power 0 {o[2][0]:.1f} / {o[3][0]:.1f} ; grid doubling moves it {max(q[3] for q in o):.2f}")
    for k,f in enumerate(FT): e=[abs(r["power1"][k]-66.4)/2.2 for r in res.values()]; P(f"WORD P5 {f}: {'PASS' if min(e)<=3 else 'FAIL'}, nearest row {min(e):.1f} errors, {sum(x<=3 for x in e)} of 4 rows within 3 errors")
    json.dump(res,open(SC+"/sun.json","w"))
if __name__=="__main__" and arg[0]=="clusters":
    M=small(); G,ups,LG,old=M.d10(); keep=dict(G["A0"]); [G["A0"].pop(f) for f in list(G["A0"]) if f!=arg[1]]; d=M.d10; M.d10=lambda:(G,ups,LG,old); M.clusters("1")
if __name__=="__main__" and arg[0]=="floors": M=small(); r=M.floors("1")[0]; json.dump(r,open(HERE+"/syn20_floors.json","w"),indent=1); [print(f,{k:(v if k!="speeds" else {n:[round(q,3) for q in w] for n,w in v.items()}) for k,v in r[f].items()}) for f in r]
if __name__=="__main__" and arg[0]=="dwarfs": small().dwarfs("1",arg[1],float(arg[2]),float(arg[3]))
if __name__=="__main__" and arg[0]=="planets":
    out("syn20_planets.out"); F=json.load(open(HERE+"/syn20_floors.json")); A0=dict(canonical=9.3603e-11,alt=1.1312e-10); PC=3.0857e16; AU=1.496e11; GMS=1.32712e20; G,a0k=rk(); rho,_=G["FB"].census_density(G["ROWS"][-1][1]); s=np.exp(np.arange(np.log(1e-9),np.log(1e8),.05))
    P("SYN20 P8. Largest stretch of the extra field at the Sun: the Sun alone in the void (its own peak counted), plus the Galaxy's central peak, plus a cloud of 1e6 Msun and 50 pc right around it")
    for i,f in enumerate(FT):
        L=F[f]["P1"][0]*1e-3; one=lambda M:(lambda q:q)(round_peak([1e-6],s,M*(2*np.pi*s)**-1.5,1+0*s,G["G"],a0k[i],1,L)[0]/1e-6); k=G["ACC"]/3.0857e19 if G["ACC"]<1 else 1/3.0857e19; c=centre(rho,s); e=1e-3; gal=max(abs(one_peak([G["R0"]+e],[0.],s,*c,G["G"],a0k[i],1,L)[0][0]-one_peak([G["R0"]-e],[0.],s,*c,G["G"],a0k[i],1,L)[0][0])/2/e,abs(one_peak([G["R0"]],[e],s,*c,G["G"],a0k[i],1,L)[1][0])/e); v=[one(1.)*k,gal*k,one(1e6)*k]; t=sum(v); st=t*9.58*AU
        ck(t<=5.2e-27 and st<=6.9e-15,f"{f}: L {L*1e3:.1f} pc: Sun alone {v[0]:.1e}, Galaxy {v[1]:.1e}, cloud {v[2]:.1e} s^-2, sum {t:.1e} (line 5.2e-27); Sun to Saturn {st:.1e} m/s^2 (line 6.9e-15)")
if __name__=="__main__" and arg[0]=="clouds":
    out("syn20_clouds.out"); sys.path.insert(0,REPO+"/hunt_2026"); import k03_gmc_efe_saturation_law as K; F=json.load(open(HERE+"/syn20_floors.json")); G,a0k=rk(); d=K.load(); pc=K.pc; rng=np.random.default_rng(20261222)
    base=np.isfinite(d["Sigma"]*d["sigv"]*d["R"]*d["M"]*d["Rgal"]*d["D"])&(d["M"]>0)&(d["R"]>0)&(d["sigv"]>0)&(d["Rgal"]>.5)&(d["D"]>0); sg=base&(d["Rang"]>2*K.BEAM_DEG)&(d["Npix"]>=20)&(d["M"]>1e4)&(d["Sigma"]>30); far=(d["glon"]>90)&(d["glon"]<270)
    # the smooth matter around: the lightest census row's column at the cloud's distance from the centre, as two Gaussian layers with the same mass and mean square height
    rho,_=G["FB"].census_density(G["ROWS"][0][1]); gas=G["FB"].rho_gas; z=np.concatenate([[0],np.geomspace(1e-4,10,3000)]); wz=2*tri(z); RR=np.geomspace(.5,60,60); lay=[]
    for R in RR:
        g=gas(np.full_like(z,R),z); st=np.maximum(rho(np.full_like(z,R),z)-g,0); lay.append([(q*wz).sum() for q in (g,st)]+[math.sqrt((q*z*z*wz).sum()/max((q*wz).sum(),1e-300)) for q in (g,st)])
    lay=np.array(lay); at=lambda R:[np.interp(math.log(R),np.log(RR),lay[:,j]) for j in range(4)]; P("SYN20 P9. Clouds of Miville-Deschenes and others 2017, k03's cuts, estimator and mocks"); P(f"   smooth layer at the Sun: gas {at(8.12)[0]/1e6:.1f}, stars {at(8.12)[1]/1e6:.1f} Msun/pc^2")
    slope=lambda x,y:np.polyfit(np.log10(x),np.log10(y),1)[0]
    for i,f in enumerate(FT):
        L=F[f]["P1"][0]; idx=np.where(sg)[0]; B=np.full(len(sg),np.nan)
        for j in idx: a=at(d["Rgal"][j]); B[j]=cloud_boost(d["M"][j],d["R"][j]/1e3,a[:2],[max(q,1e-3) for q in a[2:]],G["G"],a0k[i],L/1e3)
        big=d["R"]>2*L; a0=K.A0[f]; P(f"  {f}, L {L:.1f} pc: predicted boost of a cloud's own pull, median {np.nanmedian(B[idx]):.3f}, 5 to 95 per cent {np.nanpercentile(B[idx],5):.3f} to {np.nanpercentile(B[idx],95):.3f}; no clouds' own numbers besides mass, size and place are used for it"); V=[]
        for nm,m in (("a k03's own",sg),("b 90 < l < 270",sg&far),("c radius above 2 L",sg&big),("d both",sg&far&big)):
            n=int(m.sum())
            if n<100: P(f"     {nm:20s} {n} clouds: left out (under 100)"); continue
            g=lambda S:math.pi*K.G*S*K.Msun/pc**2/a0; S0,R0,B0=d["Sigma"][m],d["R"][m],B[m]; gi=K.G*d["M"][m]*K.Msun/((R0*pc)**2*a0); sl,se=K.fitslope(np.log10(gi),np.log10(d["alpha"][m])); fs=np.array([0,.5,1,1.5]); q=[]
            for fr in fs:
                v=[]
                for _ in range(200): at_=np.maximum(1+fr*(B0-1),1e-3); sv=np.sqrt(at_)*(1+.05*rng.standard_normal(n)); Sm=10**(.15*rng.standard_normal(n)); Rm=1+.2*rng.standard_normal(n); k=(Rm>0)&(sv>0); v.append(slope(S0[k]*Sm[k],sv[k]**2/(S0[k]*Sm[k]*R0[k]*Rm[k])*S0[k]*R0[k]))
                q.append((np.mean(v),np.std(v)))
            q=np.array(q); c=np.polyfit(q[:,0],fs,2) if np.ptp(q[:,0])>1e-3 else None; F0=(sl-q[0,0])/(q[2,0]-q[0,0]); er=math.hypot(se,q[0,1])/abs(q[2,0]-q[0,0]); V.append((nm[0],F0,er)); P(f"     {nm:20s} {n:5d} clouds: slope {sl:+.3f} +- {se:.3f}; mocks: Newton {q[0,0]:+.3f}, this law {q[2,0]:+.3f} (scatter {q[2,1]:.3f}); share f = {F0:+.2f} +- {er:.2f}; median alpha {np.median(d['alpha'][m]):.2f}")
        main=[v for v in V if v[0]=="a"][0]; h=np.ptp([v[1] for v in V if v[0] in "abc"])/2; E=math.hypot(main[2],h); z0,z1=abs(main[1])/E,abs(main[1]-1)/E; P(f"WORD P9 {f}: {'CLOUDS AGAINST IT' if z1>3 and z0<=3 else 'CLOUDS FOR IT' if z0>3 and z1<=3 else 'CANNOT TELL'} : f = {main[1]:+.2f} +- {E:.2f} ({main[2]:.2f} from counting, {h:.2f} from the subsets); f = 0 is {z0:.1f} away, f = 1 {z1:.1f}")

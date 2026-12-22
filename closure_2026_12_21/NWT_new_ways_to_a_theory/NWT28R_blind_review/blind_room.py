#!/usr/bin/env python3
"""NWT28R blind step 1, second route: weigh galaxies, count nothing. Data: Brouwer et al. 2021 lensing of isolated galaxies (Fig 3, 4 mass bins, their covariance),
lens baryonic masses from the record's lens table; SPARC curves. Own projection and own halo code. Footings never pooled."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np, json, glob, warnings; warnings.filterwarnings("ignore")
from scipy.optimize import minimize_scalar, least_squares
R0=os.path.join(os.path.dirname(os.path.abspath(__file__)),*[".."]*3,"real_research","data"); B=os.path.join(R0,"lensing_rar","brouwer2021_rar")
G=4.30092e-6; A0={"canonical":9.3603e-11*3.0857e13,"alt":1.1312e-10*3.0857e13}   # kpc (km/s)^2 / Msun ; (km/s)^2/kpc
H=70.; OM=.315
def law(Mb,r,a0): gn=G*Mb/r**2; return (gn/2+np.sqrt(gn*gn/4+gn*a0))*r*r/G          # mass the law acts like
def nfw(M,r,z=0.,cf=1.):
    rc=3*(H/1e3)**2*(OM*(1+z)**3+1-OM)/(8*np.pi*G); R2=(3*M/(4*np.pi*200*rc))**(1/3); c=cf*5.71*(M/(2e12/.7))**-.084*(1+z)**-.47; m=lambda x:np.log1p(x)-x/(1+x)
    return M*m(np.minimum(r,R2)*c/R2)/m(c)
RS=np.geomspace(.5,2e4,1400); RM=np.sqrt(RS[1:]*RS[:-1])
d=[np.loadtxt(os.path.join(B,f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt")) for i in (1,2,3,4)]; RD=d[0][:,0]*1e3; D=np.array([x[:,1]/x[:,4] for x in d])*.7/.7; n=len(RD)
cv=np.loadtxt(os.path.join(B,"Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")); C=(cv[:,4]/cv[:,6]).reshape(4,4,n,n).transpose(0,2,1,3).reshape(4*n,4*n)
ed=np.sqrt(RD[1:]*RD[:-1]); q=RD[1]/RD[0]; ed=np.r_[ed[0]/q,ed,ed[-1]*q]; f=lambda R:1-np.sqrt(np.clip(1-(R[:,None]/RM[None])**2,0,1))   # shell mass inside a cylinder
M2=f(ed); rr=np.geomspace(1,1.0001,2)
SM=np.array([np.mean(f(np.geomspace(a,b,60))/(np.pi*np.geomspace(a,b,60)[:,None]**2)*np.geomspace(a,b,60)[:,None]**2,axis=0)*2*np.log(b/a)/(b*b-a*a)/np.pi*np.pi for a,b in zip(ed[:-1],ed[1:])])
KER=(SM-np.diff(M2,axis=0)/(np.pi*(ed[1:]**2-ed[:-1]**2))[:,None])/1e6                # Msun/pc^2 per Msun in a shell, averaged over the data ring
PT=2*np.log(ed[1:]/ed[:-1])/(ed[1:]**2-ed[:-1]**2)/np.pi*np.pi/np.pi/1e6
def esd(Mf): m=Mf(RS); return m[0]*PT+KER@np.diff(m)
SM_=None
L=np.load(os.path.join(R0,"lensing_rar","lr_lenses.npz")); EDG=[8.5,10.3,10.6,10.8,11.]; HB=np.arange(8.,12.01,.1); HC=.5*(HB[1:]+HB[:-1]); BIN=[]
for i in range(4):
    s=(L["logM"]>=EDG[i])&(L["logM"]<EDG[i+1]); w=np.histogram(np.log10(L["Mgal"][s]),HB)[0]/s.sum(); BIN.append((w,float(np.median(L["z"][s])),float(np.log10(np.mean(L["Mgal"][s]))),float(np.median(np.log10(L["Mgal"][s])))))
def stack(i,F): w=BIN[i][0]; return sum(w[j]*esd(lambda r:F(10**HC[j],r)) for j in range(len(HC)) if w[j]>0)
def lens():
    out={}; CI=[np.linalg.inv(C[i*n:i*n+n,i*n:i*n+n]) for i in range(4)]; inn=RD<400
    print("Lensing (isolated lenses). x = M_200 of an added NFW lump per M_b; nothing else free; points inside 400 kpc")
    for i in range(4):
        Ci=np.linalg.inv(C[i*n:i*n+n,i*n:i*n+n][np.ix_(inn,inn)]); z=BIN[i][1]; Mb=10**BIN[i][2]
        def fit(base):
            xs=np.r_[-np.geomspace(60,.5,14),0,np.geomspace(.5,150,24)]; b=stack(i,base); c=[]
            for x in xs: m=b+np.sign(x)*(stack(i,lambda M,r:nfw(abs(x)*M,r,z)) if x else 0); r=(D[i]-m)[inn]; c.append(r@Ci@r)
            g=np.linspace(-60,150,4201); y=np.interp(g,xs,c); k=y.argmin(); ok=g[y<y[k]+1]; return g[k],ok[0],ok[-1],y[k],c[14]
        res={"no law":fit(lambda M,r:np.full_like(r,M))}
        for q,a in A0.items(): res[q]=fit(lambda M,r:law(M,r,a))
        # free power-law mass, no theory
        def mod(p): return esd(lambda r:Mb+10**p[0]*(r/100)**p[1])
        Lc=np.linalg.cholesky(Ci); s=least_squares(lambda p:Lc.T@(D[i]-mod(p))[inn],[12,.9]); cov=np.linalg.inv(s.jac.T@s.jac)
        print(f"bin {i+1}: lg mean M_b {BIN[i][2]:.2f} z {z:.2f} | "+" | ".join(f"{k}: x {v[0]:+.1f} [{v[1]:+.1f},{v[2]:+.1f}] chi2 {v[3]:.1f} (x=0: {v[4]:.1f}) of {inn.sum()}" for k,v in res.items()))
        for r in (30.,100.,300.):
            M=Mb+10**s.x[0]*(r/100)**s.x[1]; J=np.array([np.log(10),np.log(r/100)])*(M-Mb); e=np.sqrt(J@cov@J)
            print(f"   inside {r:.0f} kpc: weighed {M/Mb:.1f} +- {e/Mb:.1f} M_b; law alone supplies "+", ".join(f"{q} {law(Mb,r,a)/Mb:.1f} (room {(M-law(Mb,r,a))/Mb:+.1f})" for q,a in A0.items()))
        out[i]={k:list(map(float,v)) for k,v in res.items()}
    return out
def sparc():
    T={}
    for l in open(os.path.join(R0,"SPARC_Lelli2016c.mrt")):
        w=l.split()
        if len(w)>=18 and w[0][0].isalpha():
            try: T[w[0]]=(float(w[5]),float(w[7]),float(w[13]),int(w[17]))
            except ValueError: pass
    print("\nSPARC, disc M/L 0.5, bulge 0.7, Q 1-2, inclination >= 30: median dex(g_obs/g_model) and the added lump x (M_200 / M_b) that the curves want, points in rings")
    G_=[]
    for fn in sorted(glob.glob(os.path.join(R0,"sparc_data","*_rotmod.dat"))):
        nme=os.path.basename(fn)[:-11]; a=np.loadtxt(fn)
        if nme not in T or a.ndim<2 or T[nme][0]<30 or T[nme][3]>2: continue
        inc,L36,MHI,_=T[nme]; vb=a[:,3]*abs(a[:,3])+.5*a[:,4]**2+.7*a[:,5]**2; Mb=1e9*(.5*L36+1.33*MHI); k=(vb>0)&(a[:,1]>0)&(a[:,2]/a[:,1]<.1); k.any() and G_.append((nme,Mb,a[k,0],a[k,1],vb[k]))
    out={}
    for lo,hi in ((8,9.5),(9.5,10.25),(10.25,10.75),(10.75,11.5)):
        S=[g for g in G_ if lo<=np.log10(g[1])<hi]; print(f"lg M_b {lo}-{hi}: {len(S)} discs")
        for q,a in A0.items():
            rec=[]
            for (r1,r2) in ((5,15),(15,30),(30,100)):
                x=[];dx=[]
                for _,Mb,r,v,vb in S:
                    for ri,vi,bi in zip(r,v,vb):
                        if r1<=ri<r2:
                            gn=bi/ri; gl=gn/2+np.sqrt(gn*gn/4+gn*a); room=(vi*vi/ri-gl)*ri*ri/G; x.append(room/Mb); dx.append(np.log10(vi*vi/ri/gl))
                rec.append(f"{r1}-{r2} kpc n {len(x)}: {np.median(dx):+.3f} dex, room {np.median(x):+.2f} M_b" if len(x)>4 else f"{r1}-{r2}: few")
            print("  "+q+": "+"; ".join(rec))
        for lab,a in [("no law",0.)]+list(A0.items()):
            xs=np.r_[0,np.geomspace(.3,80,30)]; c=[]
            for x in xs:
                e=[]
                for _,Mb,r,v,vb in S:
                    gn=vb/r; gl=gn/2+np.sqrt(gn*gn/4+gn*a); m=gl+(G*nfw(x*Mb,r)/r**2 if x else 0); e.append(np.median(np.log10(v*v/r/m)))
                c.append(np.median(e))
            c=np.array(c); x0=np.interp(0,-c,xs) if c[0]>0 else 0.; print(f"   {lab:9s}: lump that centres the discs x = {x0:.1f}; offset at x = 0 / 6.41 / 30: "+" ".join(f"{np.interp(t,xs,c):+.3f}" for t in (0,6.41,30)))
def curves(M=6e10):
    J=json.load(open("blind_budget.json")); X=10**np.interp(np.log10(M),J["grid"],J["lg_ratio"]); e=np.interp(np.log10(M),J["grid"],J["err"]); print(f"\nA {M:.1e} Msun galaxy, own budget {X:.1f} M_b (1 sigma {e:.2f} dex), point baryons; lump = its cold part ({J['fc']:.2f} of it), standard concentration, not contracted")
    for r in (10.,20.,30.):
        v=lambda m:np.sqrt(G*m/r); s=f"{r:.0f} kpc: baryons {v(M):.0f}, lump without law {v(M+J['fc']*nfw(X*M,r)):.0f}"
        for q,a in A0.items(): s+=f" | {q}: law {v(law(M,r,a)):.0f}, law+lump {v(law(M,r,a)+J['fc']*nfw(X*M,r)):.0f}, law+6.41 {v(law(M,r,a)+nfw(5.41*M,r)):.0f}"
        print(s)
    print("Share of the cold lump that must go, for what is weighed above to hold (law kept):")
    for r in (30.,100.,300.): print(f"  {r:.0f} kpc: lump {J['fc']*nfw(X*M,r)/M:.2f} M_b, law's own extra "+", ".join(f"{q} {law(M,r,a)/M-1:.2f}" for q,a in A0.items()))
if __name__=="__main__":
    # projection control: point mass and a singular isothermal sphere
    t=esd(lambda r:np.full_like(r,1e11)); s=esd(lambda r:1e10*r); print("control point mass",np.round(t[[0,7,14]]*np.pi*RD[[0,7,14]]**2*1e6/1e11,3)," isothermal sphere",np.round(s[[0,7,12]]/(1e10/(4*RD[[0,7,12]])/1e6),3),"(ring averages against the value at the ring centre: 0.984 is exact for a point)")
    json.dump(lens(),open("blind_room.json","w")); sparc(); curves()

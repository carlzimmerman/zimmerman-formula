"""smooth gas discs in place of SHO23's rings, set A, no speeds. Sigma = S0 exp(-(R/h)^n) / (1 + alpha exp(-R/(k h))), four numbers S0, h, n, alpha; k fixed for all galaxies, 0.3 kpc layer as SHO23.
Fitted to SPARC's signed V_gas^2 at all radii, equal weights as in SHO23, total mass held near 1.33 M_HI (20 per cent; the rings' own total where that is off by more than 2), n from 1 to 8. python e3_gas.py fit PART OF | show"""
import os,sys,time; import e3_core as E, numpy as np, s39_try as Y; from scipy.optimize import least_squares; S=E.S; F=Y.F; OUT=os.path.join(E.LANE,"cache"); K=.4
sg=lambda p,R,k:np.exp(-(R/np.exp(p[0]))**np.exp(p[1]))/(1+np.exp(p[2]-R/(k*np.exp(p[0]))))
def fit(n,ks=(K,)):
    m=Y.model(n); x=Y._models[n]; R=m.R; g=m.g; zg=.3; L=R[-1]; e=np.concatenate([[0],np.geomspace(max(.25*R[0],.004*L),3*L,64)]); pr=1/(2*zg*np.cosh(np.clip(g.z/zg,0,60))**2); I=np.eye(65); H=np.array([(np.interp(g.R,e,I[i])*pr*g.w).sum((2,3))*1e6 for i in range(65)]); B=np.array([g.gplane(g.newton(h),R)*R for h in H]).T; W=2*H.sum((1,2)); M0=1.33e9*x["MHI"] if .5<2*m.Mg.sum()/max(1.33e9*x["MHI"],1)<2 else 2*m.Mg.sum(); y=x["g"]; ref=np.sqrt((y**2).mean()); o={}
    for k in ks:
        def res(p,out=False): q=B@sg(p,e,k); s=max(q@y/(q@q),0); M=s*(sg(p,e,k)@W); return (s,q) if out else np.concatenate([(s*q-y)/ref,[1e-3*p[2],.05*np.sqrt(len(y))*np.log(max(M,1e-9)/M0)/.2]])
        best=None
        for h in (.15,.4,.8):
            for a in (-1.,3.):
                for nn in (0.,.8):
                    r=least_squares(res,[np.log(h*L),nn,a],bounds=([np.log(.02*L),0.,-6],[np.log(2.5*L),np.log(8),9]),max_nfev=60)
                    if best is None or r.cost<best.cost: best=r
        s,q=res(best.x,True); o[k]=(best.x,s,s*q,np.tensordot(s*sg(best.x,e,k),H,1))
    return m,x,o
def rms(a,b): v=lambda q:np.sign(q)*np.sqrt(abs(q)); return np.sqrt(np.mean((v(a)-v(b))**2))
if __name__=="__main__":
    if sys.argv[1]=="fit":
        for n in F.names("A")[int(sys.argv[2])::int(sys.argv[3])]:
            f=os.path.join(OUT,f"e3gas_{n}.npz")
            if os.path.exists(f): continue
            if n not in (Y._models or {n:0}): continue
            m,x,o=fit(n,(.2,K,.8)); p,s,g2,M=o[K]; ed=np.concatenate([[0],np.sqrt(m.R[1:]*m.R[:-1]),[m.R[-1]]]); np.savez(f,p=p,s=s,g2=g2,M=M,y=x["g"],R=m.R,ring=m.sig,edges=ed,rg=m.gc[0]*m.R,alt=[rms(o[k][2],x["g"]) for k in o],MHI=x["MHI"],Mring=2*m.Mg.sum(),Rd=x["Rd"])
    else:
        T=[]; print("galaxy        rms V_gas smooth (rings) km/s | max V_gas | h n alpha | total mass over 1.33 M_HI: smooth, rings | Sigma smooth/ring at 0.5, 1, 2 Rd (Msun/pc2)")
        for n in F.names("A"):
            z=np.load(os.path.join(OUT,f"e3gas_{n}.npz")); R=z["R"]; q=np.array([.5,1,2])*z["Rd"]; e=z["edges"]; i=np.clip(np.searchsorted(e,q)-1,0,len(R)-1); r=np.where(q<=R[-1],z["ring"][i],np.nan); s=z["s"]*sg(z["p"],q,K); a,b=rms(z["g2"],z["y"]),rms(z["rg"],z["y"]); vm=np.sqrt(abs(z["y"]).max()); T.append((a,b,a/vm,*(s/np.maximum(r,1e-3)),*z["alt"])); print(f"{n:12s} {a:5.2f} ({b:4.2f}) | {vm:5.1f} | {np.exp(z['p'][0]):5.2f} {np.exp(z['p'][1]):.2f} {np.exp(z['p'][2]):8.2f} | {2*z['M'].sum()/1.33e9/z['MHI']:.2f} {z['Mring']/1.33e9/z['MHI']:.2f} | "+"  ".join(f"{u:.1f}/{v:.1f}" for u,v in zip(s,r)))
        T=np.array(T); print("median, worst rms smooth km/s",np.median(T[:,0]),T[:,0].max(),"rings",np.median(T[:,1]),T[:,1].max(),"| over V_gas max: median, worst",np.median(T[:,2]),T[:,2].max()); print("Sigma smooth/ring at .5,1,2 Rd: median",np.nanmedian(T[:,3:6],0),"16-84",np.nanpercentile(T[:,3:6],[16,84],axis=0).round(2).tolist()); print("median rms with inner length 0.2, 0.4, 0.8 h:",np.median(T[:,6:],0))

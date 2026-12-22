"""Blind repeat, part E step 1: T = log10(total pull in the plane / round relation) for SPARC on QX8's matter model. Tables to the scratch folder."""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*4)); sys.dont_write_bytecode=True; OUT=sys.argv[1]
sys.path[:0]=[HERE,os.path.join(ROOT,"closure_2026_11_06","QX8_sparc_exact_field")]; from rp_gal import *
import qx8 as Q, aqual as A; from scipy.optimize import nnls,lsq_linear; import scipy.sparse.linalg as spla
G=A.G; ZG=Q.ZG; SEC=lambda z:1/(2*ZG*np.cosh(np.clip(z/ZG,-50,50))**2)
def galaxy(q,refit):
    R=q["R"]; Rd=max(q["meta"]["Rdisk"],.05); zd=.196*Rd**.633; g=Q.grid_for(q,Q.GRID); dep=Q.Dep(g); s,ls=sgrid(R[0],R[-1],.03,1e6)
    lu=spla.splu(A.assemble(g,np.zeros((g.nr,g.nt)),1.,True).tocsc()); v2=lambda M:Q.vc2(g,lu.solve(4*np.pi*G*M.ravel()).reshape(g.nr,g.nt),R)
    SB=np.asarray(q["SBd"],float)*1e6; ps=SB>0; zero=np.zeros((3,len(s))); Md=zero; vd=0*R
    if ps.sum()>=2:
        lR,lS=R[ps],np.log(SB[ps]); Rm=lR[-1]+6*Rd; Sig=lambda x:np.where(x<=Rm,np.exp(np.where(x<=lR[-1],np.interp(x,lR,lS),lS[-1]-(x-lR[-1])/Rd)),0.)
        Md=flat(s,Sig,np.concatenate([[0],np.geomspace(1e-3,1,16)*lR[0],lR[1:],np.linspace(lR[-1],Rm,13)[1:]]),zmom(s,lambda z:np.exp(-z/zd)/2/zd,zd)); vd=v2(dep(lambda x,z:Sig(x)*np.exp(-abs(z)/zd)/2/zd))
    Vb=np.asarray(q["Vbul"],float); Mb=zero; vb=0*R
    if (Vb>0).any():
        Mr=np.maximum.accumulate(np.maximum(Vb**2*R/G,0)); rr=np.append(0,R); rh=np.diff(np.append(0,Mr))/(4/3*np.pi*np.diff(rr**3)); Mb=ball(s,rr,rh)
        vb=v2(dep(lambda x,z:np.append(rh,0.)[np.searchsorted(rr,np.sqrt(x*x+z*z),side="right")-1]))
    ed=np.concatenate([[0],np.sqrt(R[:-1]*R[1:]),[1.1*R[-1]]]); n=len(R); y=np.sign(q["Vgas"])*q["Vgas"]**2; w=np.zeros(n); B=None; Mg=zero; vg=0*R
    if (y>0).any():
        MM=[dep(lambda x,z:((x>=ed[k])&(x<ed[k+1]))*1e6*SEC(z)) for k in range(n)]; B=np.array([v2(m) for m in MM]).T      # per Msun/pc^2
        if refit:
            S0=20.; D=np.diff(np.eye(n),2,axis=0); ref=np.sqrt((y**2).mean()); w=lsq_linear(np.vstack([B,.03*ref/S0*D]),np.append(y,np.zeros(n-2)),bounds=(0,100.),max_iter=5000).x
        else:
            c=np.linalg.norm(B,axis=0)
            try: w=nnls(B/c,y,maxiter=200*n)[0]/c
            except RuntimeError: w=lsq_linear(B/c,y,bounds=(0,np.inf),lsmr_tol="auto",max_iter=10000).x/c
        Mg=rings(s,ed,w*1e6,zmom(s,SEC,ZG)); vg=B@w
    mass=np.pi*np.sum(np.diff(ed**2)*w)*1e6; o={}
    for f,a in Q.FOOT.items():
        a0=A.a0_kpc(a)
        for k in (1,0):
            T=[];off=[]
            for U in Q.NODES:
                M=Mg+U*Md+1.4*U*Mb; gN=(vg+U*vd+1.4*U*vb)/R; gx=ext(R,s,ls,M,k,G,a0); t=gN+gx; ok=(t>0)&(gN>0); T.append(np.where(ok,np.log10(np.where(ok,t,1)/np.where(ok,law(np.where(ok,gN,1),a0),1)),0.)); off.append(((M[1]/M[0]/2/s)>=1).mean())
            o[f"{f}_{k}"]=np.array(T)
    return o,mass/max(1.33e9*q["meta"]["MHI"],1),max(off),w.max(),np.sqrt(np.mean((vg-y)**2))/max(np.sqrt(np.mean(y**2)),1e-9)
if __name__=="__main__":
    GG=Q.load_sparc(); part=int(sys.argv[2]); np_=int(sys.argv[3])
    for i in range(part,len(GG),np_):
        q=GG[i]; o,mr,off,wm,res=galaxy(q,q["name"]=="UGC02953"); np.savez(os.path.join(OUT,f"T_{i:03d}.npz"),**o)
        print(f"{i:3d} {q['name']:12s} gas mass / (1.33 M_HI) {mr:.3g}  largest ring {wm:.3g} Msun/pc2  gas curve misfit {res:.3f}  share of ln s with the centre not a maximum {off:.2f}  T(k=1,can,U=.6) {o['canonical_1'][2].min():+.3f} {o['canonical_1'][2].max():+.3f}",flush=True)

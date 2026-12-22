"""Blind repeat, part F step 1: tables on SHO23's mass model and 5 x 5 nodes (UN, AN), ln(total pull / round relation), k = 1."""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*4)); sys.dont_write_bytecode=True; OUT=sys.argv[1]
sys.path[:0]=[HERE,os.path.join(ROOT,"closure_2026_12_21","SHO_shutoff_swing","SHO23_disc_field_kappa")]; from rp_gal import *
import sho23_field as SF, sho23_solver as SS
G=SS.G; J=SF.used(SF.rows())
for x in J[int(sys.argv[2])::int(sys.argv[3])]:
    m=SF.Model(x); R=x["R"]; Rd=x["Rd"]; zd=.196*Rd**.633; zg=.3; s,ls=sgrid(R[0],R[-1],.03,1e6); zero=np.zeros((3,len(s))); Md=Mb=Mg=zero
    ps=x["sb"]>0
    if ps.sum()>=2:
        lr=R[ps]; lS=np.log(x["sb"][ps]*1e6); Rm=lr[-1]+8*Rd; Sig=lambda q:np.exp(np.where(q<=lr[-1],np.interp(q,lr,lS),lS[-1]-(q-lr[-1])/Rd))
        Md=flat(s,Sig,np.concatenate([[0],np.geomspace(1e-3,1,16)*lr[0],lr[1:],np.linspace(lr[-1],Rm,15)[1:]]),zmom(s,lambda z:np.exp(-z/zd)/2/zd,zd))
    if x["b"].max()>0: M=np.maximum.accumulate(x["b"]*R/G); rr=np.append(0,R); Mb=ball(s,rr,np.diff(np.append(0,M))/(4/3*np.pi*np.diff(rr**3)))
    if m.sig.max()>0:
        n=len(R); ed=np.concatenate([[0],np.sqrt(R[1:]*R[:-1]),[R[-1]]]); zp=zmom(s,lambda z:1/(2*zg*np.cosh(np.clip(z/zg,0,60))**2),zg); h=.5*x["h"]
        Mg=rings(s,ed,m.sig*1e6,zp)+flat(s,lambda q:m.sig[-1]*1e6*np.exp(-(q-R[-1])/h),R[-1]+np.linspace(0,8*h,15),zp)
    T=np.empty((5,5,len(R)))
    for i,U in enumerate(SF.UN):
        W=Mg+U*Md+1.4*U*Mb; gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]
        for j,a in enumerate(SF.AN):
            a0=a/SS.ACC; t=gN+ext(R,s,ls,W,1,G,a0); ok=(t>0)&(gN>0); T[i,j]=np.where(ok,np.log(np.where(ok,t,1)/np.where(ok,law(np.where(ok,gN,1),a0),1)),np.nan)
    np.save(os.path.join(OUT,"F_"+x["name"]+".npy"),T); print(x["name"],f"{np.nanmin(T[2,2]):+.3f} {np.nanmax(T[2,2]):+.3f} nan {np.isnan(T).sum()}",f"sig max {m.sig.max():.3g}",flush=True)

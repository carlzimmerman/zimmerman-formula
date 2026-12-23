"""Blind repeat of SYN23, inputs: the adopted halo mass inside each radius at redshift 0 (XJ1's exact junction 'k3'), for the ordinary masses needed.
python3 -B rp_halo_tables.py -> rp_halo_tables.npz, .out. Point-mass law: M_h/M_b = sqrt(1/4+x^2)-1/2, checked here against g^2/(a0+g)=g_N. Information only."""
import os,sys,math
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
sys.dont_write_bytecode=True
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(H+"/../../../.."); XJ=REPO+"/closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"
src=open(XJ+"/xj1_lens3.py").read(); cut=src.index("# ---------------- JNT2's boundary (main mode), copied"); NS={"__file__":XJ+"/xj1_lens3.py","__name__":"lib"}; exec(compile(src[:cut],"x","exec"),NS)
KPC=3.0857e19; A0=dict(can=9.3603e-11,alt=1.1312e-10); GN=6.674e-11*1.989e30
MW=6.6721e10; RC=dict(can=(7.08e10+1.1883e10),alt=(6.42e10+1.1883e10)); CL=4.07e9
r=np.geomspace(.1,2000,1200); out={"r":r}; log=open(H+"/rp_halo_tables.out","w")
def say(*a): print(*a); print(*a,file=log)
for ft,FT in (("can","canonical"),("alt","alt")):
    for nm,M in dict(mw=MW,mw_hi=1.1*MW,mw_lo=.9*MW,mw_rc=RC[ft],cl=CL,cl_hi=1.25*CL,cl_lo=.75*CL,cl_alone=3.2e9,cl_stream=6.73e9).items():
        X,xs,xta,xf,rM=NS["halo"](FT,math.log10(M),0.); pc,M3,inf=NS["profile_E"](FT,math.log10(M),0.,"k3"); x=r*KPC/rM; m=np.array([float(M3(a)) for a in x])*M
        gN=GN*M/(r*KPC)**2; g=gN/2+np.sqrt(gN**2/4+gN*A0[ft]); hand=(g/gN-1)*M; R3=inf["xset"]*rM/KPC; k=r<R3*.999
        out[f"{ft}_{nm}"]=m; out[f"{ft}_{nm}_R3"]=R3; q=lambda a:np.interp(a,r,m)/1e10
        say(f"{ft} {nm:9s} M_b {M:.3e} R_3 {R3:6.1f} R_ta {inf['xta']*rM/KPC:6.0f} kpc; halo 1e10 Msun inside 20,50,100,200,400: "+" ".join(f"{q(a):.2f}" for a in (20,50,100,200,400))+f" all {m[-1]/1e10:.1f}; against the hand rule inside R_3 (max rel) {abs(m/hand-1)[k].max():.1e}; monotone {bool((np.diff(m)>=-1e-6*m[-1]).all())}")
np.savez(H+"/rp_halo_tables.npz",**out)

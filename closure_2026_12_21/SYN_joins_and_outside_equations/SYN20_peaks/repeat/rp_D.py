"""Blind repeat, part D: pull toward the plane at the Sun's radius, z = 1.1 kpc, over 2 pi G, on the four halo-free census rows."""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*4)); sys.dont_write_bytecode=True
sys.path.insert(0,HERE); from rp_core import *
PSR=os.path.join(ROOT,"closure_2026_12_07","PSR1_pulsar_line_of_sight_accelerations"); sys.path.insert(0,PSR)
import psr1_field as FB, psr1_eval as EV
F=EV.load_fields(ROOT); G,ACC,R0=FB.G,FB.ACC,FB.R0; KU=2*np.pi*G*1e6
ROWS=[("low","R_Lian_F_Lia"),("middle lower","R_Lian_F_Val"),("middle upper","R_APO_L_Lia"),("high","R_APO_L_Val")]
print("KZ_UNIT of the record",FB.KZ_UNIT,"mine",KU*ACC)
x,w=np.polynomial.legendre.leggauss(8)
def nod(e): e=np.asarray(e); h=np.diff(e)/2; return ((e[1:]+e[:-1])[:,None]/2+h[:,None]*x).ravel(),(h[:,None]*w).ravel()
Rq,wR=nod(np.concatenate([[0],np.geomspace(1e-3,150,90)])); zq,wz=nod(np.concatenate([[0],np.geomspace(1e-3,60,80)]))
RR,ZZ=np.meshgrid(Rq,zq,indexing="ij"); s,ls=sgrid(R0*.9,R0,.02); eR=np.exp(-Rq**2/2/s[:,None]); ez=np.exp(-zq**2/2/s[:,None])
for lab,t in ROWS:
    rho,_=FB.census_density(t); d=rho(RR,ZZ)*2*TP*RR*wR[:,None]*wz; X=eR@d; W=(X*ez).sum(1); r2=((eR*Rq**2)@d*ez).sum(1)/W; z2=(X*ez*zq**2).sum(1)/W
    p=np.array([[R0,1.1]]); gN=-float(F[f"N__{t}"]["iz"](p)[0])/ACC; o=[]; l=[]
    for a0 in (9.3603e-11,1.1312e-10):
        C=coeff(s,W,r2,z2,1,G,a0/ACC); gx=pull(R0,1.1,s,ls,C); gR=-float(F[f"N__{t}"]["iR"](np.array([[R0,0.]]))[0])/ACC; o.append((gN+gx[1][0])/KU); l.append(np.sqrt((gR+pull(R0,0,s,ls,C)[0][0])*R0)); 
    print(f"{lab:13s}{t:13s} mass {d.sum():.4e}  Newton {gN/KU:6.2f} | total canonical {o[0]:6.2f} alt {o[1]:6.2f} | in-plane speed at R0 {l[0]:.1f} / {l[1]:.1f} km/s | min a {C['a'].min():.3f} b {C['b'].min():.3f}")

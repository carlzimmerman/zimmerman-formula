import json,sys,math
import numpy as np
from scipy.special import ellipk,ellipe,j0,j1
from scipy.optimize import brentq
G='given/'
sys.path.insert(0,G)
import raw1_model as m
np.set_printoptions(precision=1,suppress=True,linewidth=190)
K=m.KPC;GN=6.674e-11
t=json.load(open(G+'mwk1_tables_simple.json'))['sealed'];R=np.array(t['grids']['P2_R'])
# direct disc V^2 in the plane, Hankel with thickness exp(-k|z|) averaged: thin approx + thickness factor 1/(1+k zd) for exp vertical
def disc_v2(c,Rk):
    k=np.linspace(1e-5,40,60001)/K  # 1/m
    Rg=np.linspace(1e-4,60,6001)*K; S=m.sigma_of_R(c,Rg)
    out=[]
    # hankel S(k)=int S J0(kR)R dR on coarse k then interp
    kc=np.concatenate([np.linspace(1e-5,3,900),np.linspace(3.005,40,1500)])/K
    H=np.array([np.trapz(S*j0(q*Rg)*Rg,Rg) for q in kc])
    zd=c['zd']; 
    if c['vert']=='exp': F=1/(1+kc*zd)
    else:
        zg=np.linspace(0,12*zd,800); w=1/np.cosh(zg/(2*zd))**2/(4*zd)*2
        F=np.array([np.trapz(w*np.exp(-q*zg),zg) for q in kc])
    kk=np.linspace(1e-5,40,40001)/K; HF=np.interp(kk,kc,H*F)
    for r in Rk: out.append(2*math.pi*GN*r*K*np.trapz(HF*j1(kk*r*K)*kk,kk)/1e6)
    return np.array(out)
comp={k:disc_v2(c,R) for k,c in m.MC.items()}
bul=GN*m.MBULGE*R*K/(R*K+m.ABULGE)**2/1e6
star=comp['thin']+comp['thick']+bul; gas=comp['HI']+comp['H2']
print('direct stars',star);print('direct gas',gas)
law=lambda gN,a:(gN+np.sqrt(gN**2+4*a*gN))/2
Vc={f:np.array(t['predictions'][f]['RMv']['B1_s1']['P2']['Vc']) for f in m.A0}
rs=np.array([sum(m.M_parts(x)) for x in R])*GN/(R*K)/1e6
print('round total V2',rs)
for i,x in enumerate(R):
    D=lambda v2:[ (law(v2*1e6/(x*K),a)-v2*1e6/(x*K))*x*K/1e6 for a in m.A0.values()]
    d=Vc['alt'][i]**2-Vc['canonical'][i]**2
    f=lambda v2:D(v2)[1]-D(v2)[0]-d
    try: v=brentq(f,1000,80000)
    except Exception as e: v=float('nan')
    print(x,'needed round V2 %.0f  mine %.0f  plane W %.0f  direct %.0f  | algebraic(plane) can %.2f table %.2f ; mine rule %.2f'%(v,rs[i],Vc['canonical'][i]**2-D(v)[0],star[i]+gas[i], math.sqrt(D(star[i]+gas[i])[0]+star[i]+gas[i]),Vc['canonical'][i], math.sqrt(D(rs[i])[0]+star[i]+gas[i])))
f=json.load(open(G+'fhs1_field.json')); r=np.array(f['r_kpc'])
for ft in m.A0:
    L=np.array(f['g']['law_'+ft]); gN=L**2/(m.A0[ft]+L); Mb=gN*(r*K)**2/GN/m.MSUN
    print(ft,[(round(r[i],1),float('%.4g'%Mb[i]), float('%.4g'%(sum(m.M_parts(min(r[i],200)))/m.MSUN))) for i in range(0,700,60)])

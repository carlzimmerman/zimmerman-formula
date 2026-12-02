#!/usr/bin/env python3
"""DRX1 survey forecast (information only, no data): form B (v3s REST reading, D10's solver imported unedited) against
Newton for the outer/inner projected dispersion ratio of nearby globular clusters. Inputs: structural columns only of the
committed Baumgardt parameter table (distance, R_GC, mass, rh_l, rh_m, rt). The Milky Way field is a crude flat 230 km/s
(forecast only). Excess = [sigma_B/sigma_N at R_out] / mean[sigma_B/sigma_N at 0.5 and 1.0 rh_l]."""
import sys, math, re, numpy as np
import os
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__),"../.."))
sys.path.insert(0, os.path.join(ROOT,"doors_push_2026_10_22/D10_native_Lstar"))
import d10_solver as S
G=6.674e-11; Msun=1.989e30; PC=3.0857e16
A0={"canonical":9.3603e-11,"alt":1.1312e-10}; LS={"canonical":(21.7,27.0),"alt":(22.9,24.6)}
def num(s): return float(re.split(r"\s*\+-|\s", s.strip().replace(" · 10","e").replace("·","e"))[0]) if "·" not in s else float(s.split("+-")[0].strip())*10**float(s.split("10")[-1])
rows=[l.rstrip("\n").split("\t") for l in open(os.path.join(ROOT,"real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")) if not l.startswith("#")]
hdr=rows[0]; ix={h:i for i,h in enumerate(hdr)}
def mass(s):
    m=re.match(r"\s*([\d.]+)\s*\+-\s*[\d.]+\s*·\s*10(\d+)",s); return float(m.group(1))*10**int(m.group(2))
def f0(s): return float(s.split("+-")[0])
def jeans(rf,gr,am,al,Rl):
    # mass field gr at radii rf (units: mass Plummer a=1); tracer Plummer scale al/am
    b=al/am; r=np.geomspace(rf[0],rf[-1],6000); g=np.interp(np.log(r),np.log(rf),gr)
    nu=(1+(r/b)**2)**-2.5; f=nu*g; seg=0.5*(f[1:]+f[:-1])*np.diff(r); P=np.concatenate([np.cumsum(seg[::-1])[::-1],[0]])
    t=np.concatenate([[0],np.geomspace(1e-5,r[-1],4000)]); out=[]
    for R in Rl:
        rr=np.sqrt(R*R+t*t); I=np.trapz(np.interp(rr,r,P,right=0),t); Sig=np.trapz((1+(rr/b)**2)**-2.5,t); out.append(I/Sig)
    return np.array(out)
grid=S.Grid2D(rin=1e-3,rout=1e4,nper=17,Nt=16)
def gmw(R): return (230e3)**2/(R*1e3*PC)  # crude flat 230 km/s (forecast only)
print("name Rsun RGC M rh_l rh_m rt | foot: excess(outer)/excess(inner) for L* lo/hi, L*0 ; R_out/rt")
for r in rows[1:]:
    try:
        name=r[0].strip(); Rs=f0(r[ix["R_sun[kpc]"]]); Rg=f0(r[ix["R_GC[kpc]"]]); M=mass(r[ix["Mass[Msun]"]])
        rhl=float(r[ix["rh_l[pc]"]]); rhm=float(r[ix["rh_m[pc]"]]); rt=float(r[ix["rt[pc]"]])
    except Exception as e: continue
    if Rs>7 or M<5e4: continue
    am=rhm/1.305; Rin=np.array([0.5,1.0])*rhl; Rout=min(4*rhl,0.3*rt); Rl=np.concatenate([Rin,[0.5*(2*rhl+Rout),Rout]])/am
    line=f"{name[:14]:14s} {Rs:4.1f} {Rg:5.1f} {M:8.2e} {rhl:5.2f} {rhm:5.2f} {rt:6.1f} |"
    for f,a0 in A0.items():
        y=G*M*Msun/((am*PC)**2*a0); xe=gmw(Rg)/a0
        rfN=grid.re[1:-1]; sN=jeans(rfN,S.plummer_gN(rfN,y),am,rhl,Rl)
        ex=[]
        for Ls in LS[f]+(0.0,):
            sv=S.Solver2D(grid,y,xe,Ls/am); sv.solve(); rf,gr=sv.field_monopole(); s2=jeans(rf,gr,am,rhl,Rl)
            q=np.sqrt(s2/sN); ex.append(q[3]/q[:2].mean())
        line+=f" {f[:3]} {ex[0]:.3f}/{ex[1]:.3f} L0 {ex[2]:.3f};"
    print(line+f" Rout {Rout:.1f}pc={Rout/rt:.2f}rt")

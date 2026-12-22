"""SHO40 check, mass models only: this lane's tables for set B (finite volumes) against a scale-free sum over belts (../SHO39_disc_equation/R7_stream_drag/r7_kern.py). No speeds.   s40_check.py"""
import sys,numpy as np, s40_core as C; C.guard("B"); import r7_kern as KN, sho23_solver as S, sho23_field as SF
w=[]; big=[]
for n in C.F.names("B"):
    x=C.F.NM[n]; k=C.F.C.used(x); m=C.Y.model(n)
    if m is None or not k.any(): continue
    t=C.tab("tipped")(x); d=[]
    for i in (1,2,3):
        U=SF.UN[i]; M=m.Mg+U*m.Md+1.4*U*m.Mb; e=m.g.rf; cum=np.maximum(np.concatenate([[0],2*M.sum(1).cumsum()]),1e-6); gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; Mb=lambda r:np.exp(np.interp(np.log(r),np.log(e[1:]),np.log(cum[1:])))*np.minimum(1,(r/e[1])**3)
        for j in (1,2,3): a0=SF.AN[j]/S.ACC; c=KN.cloud(Mb,a0,S.G,.02*m.R[0],60*m.R[-1]); g=gN+c(m.R,0*m.R)[0]; r=S.nu_s(np.maximum(gN,1e-9)/a0)*gN; ok=(g>0)&(r>0); d.append(np.where(ok,np.maximum(np.log(np.where(ok,g,1)/np.where(ok,r,1)),C.FLOOR),C.FLOOR)-t[i,j])
    d=np.array(d)[:,k]; w.append(np.sqrt((d**2).mean())); a=np.abs(d).max(0); big.append((round(float(a.max()),2),n,round(float(m.R[k][a.argmax()]),2)))
print(f"{len(w)} galaxies of set B, ln g, second method minus the lane's tables: median rms {np.median(w):.4f}, 90 per cent below {np.percentile(w,90):.4f}; largest points (difference, galaxy, radius in kpc): {sorted(big)[::-1][:6]}")

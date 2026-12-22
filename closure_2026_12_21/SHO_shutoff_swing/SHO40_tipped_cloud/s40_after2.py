"""SHO40, written AFTER the one run and deciding nothing: how much of the deciding number rests on the numerical method. Same rule, sample, fit and freedom; only the tables of the tipped cloud come from a second method (scale-free sum over belts, R7's r7_kern.py) in place of finite volumes.   s40_after2.py [SET]"""
import sys,json,os,numpy as np; SETS=sys.argv[1] if len(sys.argv)>1 else "B"; sys.argv=["x",SETS]
import s40_core as C; C.guard(SETS); import s40_test as T, r7_kern as KN, sho23_solver as S, sho23_field as SF
Z={}
def second(x):
    n=x["n"]
    if n in Z: return Z[n]
    m=C.Y.model(n)
    if m is None: Z[n]=x["T"]; return Z[n]
    o=np.zeros((5,5,len(m.R))); e=m.g.rf
    for i,U in enumerate(SF.UN):
        M=m.Mg+U*m.Md+1.4*U*m.Mb; cum=np.maximum(np.concatenate([[0],2*M.sum(1).cumsum()]),1e-6); gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; Mb=lambda r:np.exp(np.interp(np.log(r),np.log(e[1:]),np.log(cum[1:])))*np.minimum(1,(r/e[1])**3)
        for j,a in enumerate(SF.AN): a0=a/S.ACC; g=gN+KN.cloud(Mb,a0,S.G,.02*m.R[0],60*m.R[-1])(m.R,0*m.R)[0]; r=S.nu_s(np.maximum(gN,1e-9)/a0)*gN; ok=(g>0)&(r>0); o[i,j]=np.where(ok,np.maximum(np.log(np.where(ok,g,1)/np.where(ok,r,1)),C.FLOOR),C.FLOOR)
    Z[n]=o; return o
T.TAB[2+list(C.VAR).index("tipped")]=second; o=T.judge(SETS,("clean","free",.03,False,1),laws=("round","action","settling","tipped"),left=False); w=json.load(open(T.f_(SETS,0)))
for a,b in (("settling","tipped"),("round","tipped")):
    q,p=T.st(o,a,b),T.st(w,a,b); d=q["e"]-p["e"]; i=np.argsort(-np.abs(d))[:5]; print(f"set {SETS}, clean, a0 free, {b} over {a}: second tables {T.fmt(q)}; the run {T.fmt(p)}; galaxies that move most: "+", ".join(f"{o['names'][k]} {d[k]:+.1f}" for k in i))

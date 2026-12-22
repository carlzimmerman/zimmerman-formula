"""SHO40: the tipped cloud, one rule with one frozen constant, tested once on galaxies that had no part in choosing it. Tables of ln(g / g_round) on SHO23's 5 x 5 nodes (mass-to-light, a0), mass models only, no speeds.
Extra mass: M_c(<r) = [nu(g_s/a0) - 1] M_b(<r), g_s = G M_b(<r)/r^2, nu(y) = 1/2 + sqrt(1/4 + 1/y) (the law mu = x/(1+x) for the baryons inside r). It is real mass: its pull is Newton's, solved together with the baryons'.
Shape: the shell at r is spread evenly in sin(latitude) between -s and s. s = 1 is a round shell. s = 1 - w, w = 1/(1 + (t H0/0.02)^2), t = time of one orbit at r on the law, H0 = 67.4. 0.02 and the form of w are those frozen in A13.
Beside, deciding nothing: 'rate' s = 1 - exp(-0.02/(t H0)) (a fixed loss of tilt per orbit), 'fixed' s = 0.4 everywhere, 'kpc4' and 'rd2' the same w with t H0/0.02 replaced by r / 4 kpc and r / 2 disc lengths, 'cloud' s = 1.
s40_core.py tables SETS PROCS"""
import os,sys,subprocess,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.abspath(os.path.join(H,"..","SHO39_disc_equation")); sys.dont_write_bytecode=True; sys.path[:0]=[L,os.path.join(L,"R7_stream_drag"),H]; os.chdir(L)
import s39_fit as F, s39_ord as O, s39_final as Z, s39_cand as K, s39_try as Y
VAR=("tipped","rate","fixed","kpc4","rd2","cloud"); FLOOR=-3.; H0=67.4e-3
def frozen():
    """the criteria are committed and unchanged"""
    q=lambda *a:subprocess.run(["git","-C",H,*a],capture_output=True,text=True).stdout.strip(); return bool(q("log","-1","--format=%h","--","FROZEN_CRITERIA.md")) and not q("status","--porcelain","--","FROZEN_CRITERIA.md")
def guard(sets):
    if set(sets)-{"A"} and not frozen(): sys.exit("refused: FROZEN_CRITERIA.md is not committed")
def solve(m,Rd):
    """tables for a SHO23 mass model m"""
    import sho23_solver as S, sho23_field as SF
    g=m.g; rf=g.rf; o={v:np.full((5,5,len(m.R)),FLOOR) for v in VAR}; c=np.cos(g.tf); lo,hi=c[1:],c[:-1]
    for i,U in enumerate(SF.UN):
        M=m.Mg+U*m.Md+1.4*U*m.Mb; gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; Mb=np.maximum(2*M.sum(1).cumsum(),1e-9); gs=S.G*Mb/rf[1:]**2
        for j,a in enumerate(SF.AN):
            a0=a/S.ACC; nu=S.nu_s(gs/a0); dM=np.maximum(np.diff(np.concatenate([[0],(nu-1)*Mb])),0); u=2*np.pi*rf[1:]/np.sqrt(rf[1:]*nu*gs)*H0/.02; rnd=S.nu_s(np.maximum(gN,1e-9)/a0)*gN
            op=dict(tipped=1-1/(1+u*u),rate=1+np.expm1(-1/np.maximum(u,1e-9)),fixed=np.full_like(u,.4),kpc4=1-1/(1+(rf[1:]/4)**2),rd2=1-1/(1+(rf[1:]/2/Rd)**2),cloud=np.ones_like(u))
            for v in VAR:
                s=np.clip(op[v],.02,1); s=np.sqrt(s*np.concatenate([[s[0]],s[:-1]])); fr=np.clip(np.minimum(hi[None],s[:,None])-lo[None],0,None)/s[:,None]; p=g.gplane(g.newton(M+dM[:,None]/2*fr),m.R); ok=(p>0)&(rnd>0)
                o[v][i,j]=np.where(ok,np.maximum(np.log(np.where(ok,p,1)/np.where(ok,rnd,1)),FLOOR),FLOOR)          # no inward pull at a radius: floor, not the action's value
    return o
def _one(n):
    f=os.path.join(H,"cache",n+".npz")
    if not os.path.exists(f):
        m=Y.model(n)
        if m is not None: np.savez(f+f".{os.getpid()}.npz",**solve(m,F.NM[n]["Rd"])); os.replace(f+f".{os.getpid()}.npz",f)
def tables(names,procs=3):
    from multiprocessing import get_context
    with get_context("fork").Pool(procs) as p: list(p.imap_unordered(_one,names,chunksize=1))
    print("tables for",sum(os.path.exists(os.path.join(H,"cache",n+".npz")) for n in names),"of",len(names),"galaxies")
_t={}
def tab(v):
    def f(x):
        n=x["n"]
        if n not in _t: p=os.path.join(H,"cache",n+".npz"); _t[n]=dict(np.load(p)) if os.path.exists(p) else None
        return x["T"] if _t[n] is None else _t[n][v]
    return f
if __name__=="__main__": guard(sys.argv[2]); tables(F.names(sys.argv[2]),int(sys.argv[3]))

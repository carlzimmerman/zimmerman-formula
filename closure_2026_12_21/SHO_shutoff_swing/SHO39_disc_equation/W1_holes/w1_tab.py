"""W1: mechanisms written directly at the galaxy's radii (rings of the light and gas profiles). python3 w1_tab.py KEY ... ; rows in ../parts/trials_W1.tsv"""
import os,sys,time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_vars as V, s39_try as Y, s39_ord as O
yb,nu,G=V.yb,V.nu,V.G; C=V.C
def ln(f): return V.tabf(lambda x,i,j:np.log(np.clip(f(x,i,j),.05,20)))
def rnd(x,i,j): y,g,a=yb(x,i,j); return nu(y)*g
ct=np.cos((np.arange(240)+.5)/240*np.pi)
def rings(x,i,sub=5):
    """ring radii and masses of gas plus stars (bulge as a central mass is left out)"""
    e=O.edges(x["R"]); s=(np.maximum(x["gas"],0)+np.exp(C.UN[i])*x["star"])*1e6; r=np.concatenate([a+(np.arange(sub)+.5)/sub*(b-a) for a,b in zip(e[:-1],e[1:])]); d=np.repeat(np.diff(e)/sub,sub); return r,2*np.pi*r*d*np.repeat(s,sub)
def clump(m):
    def f(x,i,j):
        y,g,a=yb(x,i,j); M=np.maximum(g*x["R"]**2/G,m); q=m/M; two=(2/3)*((1+q)**1.5-1-q**1.5)/q; n=nu(y); return (1+(n-1)*two)/n
    return ln(f)
def orbit(tau):          # Myr; the law reads the pull vector averaged with an exponential memory along the orbit
    def f(x,i,j): y,g,a=yb(x,i,j); W=np.sqrt(rnd(x,i,j)/x["R"])*1.02271e-3; return nu(y/np.sqrt(1+(W*tau)**2))/nu(y)
    return ln(f)
def current(s,v0):       # extra vector field sourced by the mass current, acting back on moving matter; s = +1 like currents attract
    def f(x,i,j):
        R=x["R"]; g=rnd(x,i,j); v=np.sqrt(g*R); r,m=rings(x,i); u=np.interp(r,R,v); h=.2*x["Rd"]; d2=R[:,None,None]**2+r[None,:,None]**2-2*R[:,None,None]*r[None,:,None]*ct+h*h
        B=(G*m*u/v0/r*((r[None,:,None]*(r[None,:,None]-R[:,None,None]*ct))/d2**1.5).mean(2)).sum(1); return 1-s*v*B/v0/g
    return ln(f)
def gasw(e):
    def f(x,i,j): y,g,a=yb(x,i,j); q=np.maximum(g+e*x["g"]/x["R"],.05*g); return nu(q/a)*q/(nu(y)*g)
    return ln(f)
def sheetc(b,shift=True): # coupling C = 1 + b s/(1+s), s = 2 pi G Sigma / a0; the force is -grad(C Phi), Phi of the round relation, zero at ten times the last radius
    def f(x,i,j):
        R=x["R"]; g=rnd(x,i,j); s=V.sheet(x,i)/yb(x,i,j)[2]; Cc=1+b*s/(1+s); lr=np.log(R); P=np.concatenate([[0],np.cumsum((g[1:]*R[1:]+g[:-1]*R[:-1])/2*np.diff(lr))]); P=P-P[-1]-g[-1]*R[-1]*np.log(10); dC=np.gradient(Cc,R) if len(R)>1 else 0*R; return Cc+(P*dC/g if shift else 0)
    return ln(f)
def point(c): return ln(lambda x,i,j:nu(np.sqrt(np.maximum(yb(x,i,j)[0]**2+c*(V.sheet(x,i)/yb(x,i,j)[2])**2,1e-4*yb(x,i,j)[0]**2)))/nu(yb(x,i,j)[0]))
def shear(b):
    def f(x,i,j):
        y,g,a=yb(x,i,j); R=x["R"]; q=1-O.gradln(x,np.sqrt(rnd(x,i,j)*R)) if len(R)>3 else np.ones(len(R)); return (1+(nu(y)-1)*(1+b*(np.clip(q,0,1.5)-1)))/nu(y)
    return ln(f)
def whole():             # every element pulls with its share of the round law of the whole mass
    def f(x,i,j):
        y,g,a=yb(x,i,j); R=x["R"]; r,m=rings(x,i); h=.1*x["Rd"]; Mb=x["b"][-1]*np.exp(C.UN[i])/.5*R[-1]/G; M=m.sum()+Mb; s=np.sqrt(R[:,None,None]**2+r[None,:,None]**2-2*R[:,None,None]*r[None,:,None]*ct+h*h); ex=lambda s:a*(np.sqrt(.25*(G*M/s/s/a)**2+G*M/s/s/a)-.5*G*M/s/s/a)
        e=(m*(ex(s)*(R[:,None,None]-r[None,:,None]*ct)/s).mean(2)).sum(1)/M+Mb/M*ex(R); return (g+e)/(nu(y)*g)
    return ln(f)
Q={"clump6":(clump(1e6),"tracer's own field","cloud 1e6 Msun, not a constant of the law"),"clump7":(clump(1e7),"tracer's own field","cloud 1e7 Msun"),
"orbit30":(orbit(30.),"orbit memory","30 Myr, FITTED"),"orbit100":(orbit(100.),"orbit memory","100 Myr, FITTED"),
"curp300":(current(1,300.),"mass current","like currents attract, 300 km/s, FITTED"),"curm300":(current(-1,300.),"mass current","like currents repel, 300 km/s, FITTED"),"curm600":(current(-1,600.),"mass current","like currents repel, 600 km/s, FITTED"),
"gasp":(gasw(.3),"gas and stars differ","gas counts 1.3, FITTED"),"gasm":(gasw(-.3),"gas and stars differ","gas counts 0.7, FITTED"),
"sheetp":(sheetc(.05),"sheet coupling","+0.05, FITTED"),"sheetm":(sheetc(-.05),"sheet coupling","-0.05, FITTED"),"sheetm0":(sheetc(-.3,False),"sheet coupling","-0.3, potential term dropped (no action)"),
"pointp":(point(1/3),"pointwise law in the layer","1/3 = mean over a thin sheet"),"pointm":(point(-1/3),"pointwise law in the layer","-1/3 (no action)"),
"shearp":(shear(.3),"shear of the flow","+0.3, FITTED"),"shearm":(shear(-.3),"shear of the flow","-0.3, FITTED"),"whole":(whole(),"whole-mass kernel","none")}
if __name__=="__main__":
    for k in sys.argv[1:]:
        f,fam,c=Q[k]; t=time.time(); r=Y.score("W1_"+k,f,fam,constants=c,log="W1",procs=1); print("   clean, three largest gains:",sorted(((round(v,1),n) for n,v in r["clean"]["each"].items()),reverse=True)[:3],f"{time.time()-t:.0f} s",flush=True)

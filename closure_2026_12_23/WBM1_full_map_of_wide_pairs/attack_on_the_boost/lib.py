import sys; sys.dont_write_bytecode=True
import os, numpy as np
ROOT="REPO"; O=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,ROOT+"/closure_2026_12_03/DR4CS1_shell_250_500pc")
import cs1_harness as H
wbp=H.wbp; H.models()
SCR="WORK/wbaudit/blind/stars_%s.npz"
F=("canonical","alt")
def load(s):
    d=np.load(SCR%s); return {k:d[k] for k in d.files}
def angsep(a1,d1,a2,d2):
    a1,d1,a2,d2=map(np.radians,(a1,d1,a2,d2))
    h=np.sin((d2-d1)/2)**2+np.cos(d1)*np.cos(d2)*np.sin((a2-a1)/2)**2
    return 2*np.degrees(np.arcsin(np.sqrt(h)))*3600
def derive(S,off=1.0,dm=None,mfun=None):
    """returns dict of sep,vperp,M1,M2,d"""
    p1=S['parallax1']-off*S['parallax_offset1']; p2=S['parallax2']-off*S['parallax_offset2']
    d=500/p1+500/p2; th=angsep(S['ra1'],S['dec1'],S['ra2'],S['dec2']); sep=th/p1
    if dm is None: dm=np.stack([S['pmra1']-S['pmra2'],S['pmdec1']-S['pmdec2']],1)
    v=4.74047*np.hypot(dm[:,0],dm[:,1])*d/1000
    m=[(mfun or wbp.mass_of_MG)(S['phot_g_mean_mag'+n]-5*np.log10(d/10)) for n in '12']
    return dict(sep=sep,v=v,M1=m[0],M2=m[1],d=d,th=th,dm=dm)
def gv(sep,v,M):
    s=sep*H.KAU; return H.G*M*H.MSUN/s**2, v*1e3/np.sqrt(H.G*M*H.MSUN/s)
def fit(g,v,m=None,nb=8,seed=0):
    """mean over bootstrap seeds"""
    r={}
    for f in F:
        x=np.array([H.gamma_fit(g,v,f,np.random.default_rng(900+seed+k),m)[:3] for k in range(nb)]); r[f]=x.mean(0)
    return r
def fitD(D,m=None,**k): return fit(*gv(D['sep'],D['v'],D['M1']+D['M2']),m=m,**k)
def show(n,r,b=None):
    print("%-46s"%n+"  ".join("%s %.4f s%.3f k%.4f"%(f[:3],*r[f])+("  d%+.4f"%(r[f][0]-b[f][0]) if b else "") for f in F),flush=True)

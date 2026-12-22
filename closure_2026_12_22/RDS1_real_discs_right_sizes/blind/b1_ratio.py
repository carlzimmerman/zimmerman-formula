"""TH50/R_d of an edge-on exponential disc as a flattened 2-D Sersic fit sees it."""
import numpy as np
from scipy.special import k1, gammainc
from scipy.optimize import least_squares, brentq
from scipy.ndimage import gaussian_filter
h=0.2
def image(px,ss,s,Lx=12.,Lz=4.):
    # pixel-averaged (ss x ss) image, blurred before averaging
    d=px/ss; nx=int(round(2*Lx/d)); nz=int(round(2*Lz/d))
    x=(np.arange(nx)+.5)*d-Lx; z=(np.arange(nz)+.5)*d-Lz
    ax=np.abs(x); I=(ax*k1(ax))[:,None]/np.cosh(np.clip(z/h,-300,300))**2
    if s>0: I=gaussian_filter(I,s/d,truncate=6)
    return I,x,z,ss
def bin_(I,ss): return I.reshape(I.shape[0]//ss,ss,I.shape[1]//ss,ss).mean((1,3))
def bn(n): return brentq(lambda b:gammainc(2*n,b)-.5,1e-6,60)
def fit(px,s_img,s_mod,ss=2,wt=None,Lx=12.,Lz=4.):
    I,x,z,ss=image(px,ss,s_img,Lx,Lz); D=bin_(I,ss); d=x[1]-x[0]
    X,Z=np.meshgrid(x,z,indexing='ij')
    W=np.ones_like(D) if wt is None else wt(D)
    def f(p):
        lr,n,q=p; r=np.sqrt(X**2+(Z/q)**2)/np.exp(lr)
        M=np.exp(-bn(n)*(r**(1/n)-1))
        if s_mod>0: M=gaussian_filter(M,s_mod/d,truncate=6)
        M=bin_(M,ss); a=(W*M*D).sum()/(W*M*M).sum()
        return (np.sqrt(W)*(D-a*M)).ravel()
    r=least_squares(f,[np.log(1.5),.8,.2],bounds=([-2,.2,.15],[2,6,1.]),x_scale=[.1,.1,.05])
    return np.exp(r.x[0]),r.x[1],r.x[2],r.cost
if __name__=='__main__':
    for lab,a in [('blurred image, model not blurred  ',(.08,.14,0.)),
                  ('same, finer pixels                ',(.05,.14,0.)),
                  ('blurred image, model blurred too  ',(.08,.14,.14)),
                  ('no blur anywhere                  ',(.08,0.,0.))]:
        print(lab,'TH50/Rd %.4f n %.3f q %.3f cost %.4g'%fit(*a),flush=True)
    for k in (.03,.3): print('noise from light too, sky level',k,'TH50/Rd %.4f n %.3f q %.3f cost %.3g'%fit(.08,.14,0.,wt=lambda D:1/(D+k)))
    # true half-light along the axis for scale
    x=np.linspace(1e-4,20,200001); c=np.cumsum(x*k1(x)); print('half of light within |x| =',x[np.searchsorted(c,c[-1]/2)])

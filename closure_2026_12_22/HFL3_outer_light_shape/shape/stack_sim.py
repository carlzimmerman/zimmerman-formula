"""(1) how much the SDSS blur rounds the outer light; (2) what the outline of a mean image says about the mean flattening."""
import numpy as np, fitz
from scipy.signal import fftconvolve
from pop import local, HOLD, rng
# --- r-band PSF of D'Souza Fig. 5 (native pixel 0.396 arcsec = 0.71 kpc at their common z=0.1)
g=fitz.open("../inputs/arxiv_1404.2123.pdf")[4].get_drawings()[250]
P=[(it[1].x,it[1].y) for it in g['items']]+[(g['items'][-1][2].x,g['items'][-1][2].y)]; P=np.array(P)
rp=10**(1+(P[:,0]-426.47)/104.96); mp=(P[:,1]-407.6)/12.29
print('PSF r[pix]:mag', ' '.join('%.1f:%.1f'%t for t in zip(rp,mp)))
N=801; y,x=np.mgrid[:N,:N]-N//2; R=np.hypot(x,y).astype(float)
sl=(mp[-1]-mp[-5])/np.log10(rp[-1]/rp[-5])
lr=np.log10(np.maximum(R,.5)); m=np.interp(lr,np.log10(rp),mp); m=np.where(R>rp[-1],mp[-1]+sl*(lr-np.log10(rp[-1])),m)
psf=10**(-.4*m); psf[R<rp[0]]=1; psf/=psf.sum()
def ser(n,Re,q):   # Re major axis, pixels; 3x3 oversampled centre by softening
    r=np.sqrt(x**2+(y/q)**2+.15); b=2*n-1/3; return np.exp(-b*((r/Re)**(1/n)-1))
def ell(I,a):
    c=N//2; X=np.arange(N//2)
    lx=np.log(I[c,c:c+N//2]); ly=np.log(I[c:c+N//2,c]); v=np.interp(a,X,lx)
    return 1-np.interp(-v,-ly,X)/a
print('\nblur: true e=0.25 constant with radius; outline e after blur at R kpc')
for lab,Re in (('10.0-10.5',2.6),('10.5-11.0',4.2),('11.0-11.4',7.5)):
    for n in (3,4,5.5):
        I=ser(n,Re/.71,.75); J=fftconvolve(I,psf,'same')
        print(lab,'n',n,'Re',Re,' '.join('%d:%.3f'%(r,ell(J,r/.71)) for r in (6,9,13,17,21,26,30,38,51)))
print('\noutline of the mean image, power-law light I ~ a^-gam')
def outline(eo,d,gam,pw,clip=False):
    q=1-eo; A=q**(-pw)
    fx=A*(np.cos(d)**2+np.sin(d)**2/q**2)**(-gam/2); fy=A*(np.sin(d)**2+np.cos(d)**2/q**2)**(-gam/2)
    # scatter of brightness 0.25 dex at a given radius
    s=10**rng.normal(0,.25,len(q)); fx=fx*s; fy=fy*s
    if clip:
        f=lambda v: v[(v>np.quantile(v,.1))&(v<np.quantile(v,.9))].mean()
    else: f=np.mean
    return 1-(f(fy)/f(fx))**(1/gam)
for c in HOLD:
    ei=local(c,200000); ei=ei[ei<.7]
    for lab,eo in (('same shape x0.6',.6*ei),('x0.9',.9*ei)):
        for tw in (0,15,25):
            d=np.deg2rad(tw)*rng.normal(size=len(ei)); t=(eo*np.cos(2*d)).mean()
            print(c,lab,'twist',tw,'true <e cos2d> %.3f'%t,'outline/true:',' '.join('g%g p%g %.2f/%.2f'%(G,pw,outline(eo,d,G,pw)/t,outline(eo,d,G,pw,True)/t) for G in (2.5,3.5) for pw in (0,.5,1)))

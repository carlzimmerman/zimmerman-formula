from lib import *
from scipy.ndimage import uniform_filter
class Map:
    P=0.5/60
    def __init__(s,ra=None,dec=None,T=8,load=True):
        s.reg=[(127.,241.,-6.,5.,0.),(-32.,56.,-37.,-26.,-31.5)]   # ra0,ra1,dec0,dec1,ref
        if load: 
            f=np.load(D+'map.npz'); s.m=[f['m0'],f['m1']]; return
        ra=wrap(ra); s.m=[]
        for r0,r1,d0,d1,ref in s.reg:
            dx=s.P/np.cos(np.radians(ref)); nx=int((r1-r0)/dx)+1; ny=int((d1-d0)/s.P)+1
            k=(ra>r0)&(ra<r1)&(dec>d0)&(dec<d1); ix=((ra[k]-r0)/dx).astype(int); iy=((dec[k]-d0)/s.P).astype(int)
            h=np.bincount(iy*nx+ix,minlength=nx*ny).reshape(ny,nx).astype('f4'); b9=uniform_filter(h,3,mode='constant')*9
            s.m.append((h>=1)|(b9>=T-.01)); print('region',ref,'pixels',s.m[-1].sum(),'own>=1',(h>=1).sum(),'filled extra',((h<1)&(b9>=T-.01)).sum(),'mean per filled',h[s.m[-1]].mean())
        np.savez(D+'map.npz',m0=s.m[0],m1=s.m[1])
    def area(s):
        A=[]
        for (r0,r1,d0,d1,ref),m in zip(s.reg,s.m):
            dy=d0+(np.arange(m.shape[0])+.5)*s.P; A.append((m.sum(1)*np.cos(np.radians(dy))).sum()*s.P**2/np.cos(np.radians(ref)))
        return A
    def __call__(s,ra,dec):
        out=np.zeros(ra.shape,bool)
        for (r0,r1,d0,d1,ref),m in zip(s.reg,s.m):
            k=(ra>r0)&(ra<r1)&(dec>d0)&(dec<d1); dx=s.P/np.cos(np.radians(ref)); out[k]=m[((dec[k]-d0)/s.P).astype(int),((ra[k]-r0)/dx).astype(int)]
        return out
if __name__=='__main__':
    M=Map(np.load(D+'s_ra.npy'),np.load(D+'s_dec.npy'),load=False); print('area deg2',M.area(),sum(M.area()))
    b=np.load(D+'bright.npz'); u=M(wrap(b['ra']),b['dec']); k=b['masked']==0
    print('usable among masked==0: %.4f ; among masked==1: %.4f'%(u[k].mean(),u[~k].mean()))
    # randoms: density of unmasked bright galaxies per usable area, by region; and randoms
    for reg in (k&(b['dec']>-10),k&(b['dec']<-10)): print('bright per deg2',reg.sum())

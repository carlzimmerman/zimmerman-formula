# selection, quarters, tile assignment. Own code.
import json,numpy as np
from astropy.io import fits
R='REPO'
B='SCRATCH/blind_x/'
l=np.load(R+'/_external_data/rgx1/lens.npz'); lam=np.load(R+'/_external_data/rgx1/flags.npz')['lam']
ra,dec,z,m,ur=[l[k] for k in('ra','dec','z','mid','ur')]
print('all',len(ra),'nan lam',np.isnan(lam).sum(),'lam range',np.nanmin(lam),np.nanmax(lam),'z',z.min(),z.max(),'mid',m.min(),m.max(),'ur nan',np.isnan(ur).sum())
ok=(m>=10.9)&(m<11.3)&(z>=.1)&(z<.5)&np.isfinite(lam)&np.isfinite(ur)
red=ur>2.2
zs=np.floor((z-.1)/.05+1e-9).astype(int)
q=np.full(len(ra),-1)
for s in range(8):
    i=np.where(ok&red&(zs==s))[0]
    e=np.quantile(lam[i],[.25,.5,.75])
    j=np.where(ok&(zs==s))[0]
    q[j]=np.searchsorted(e,lam[j],side='left')   # lam<=edge -> lower quarter
    print('slice',s,'red',len(i),'blue',(ok&~red&(zs==s)).sum(),'edges',np.round(e,2),'red per quarter',np.bincount(q[i],minlength=4),'blue',np.bincount(q[j][~red[j]],minlength=4))
src=json.load(open(B+'files.json'))
names=sorted(src); cen=np.array([[fits.getheader(src[n][0],0)[k] for k in('CRVAL1','CRVAL2')] for n in names])
def tile(ra,dec,chunk=200000):
    r,d=np.radians(ra),np.radians(dec); v=np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
    a,b=np.radians(cen).T; c=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]
    t=np.empty(len(ra),int)
    for k in range(0,len(ra),chunk): t[k:k+chunk]=np.argmax(v[k:k+chunk]@c.T,1)
    # SIN projection pixel, image is 3240 x 3240, crpix 1620.5 (0-based 1619.5)
    r0,d0=np.radians(cen[t]).T
    x=np.cos(d)*np.sin(r-r0); y=np.sin(d)*np.cos(d0)-np.cos(d)*np.sin(d0)*np.cos(r-r0)
    cosc=np.sin(d)*np.sin(d0)+np.cos(d)*np.cos(d0)*np.cos(r-r0)
    s=np.degrees(1)/0.0011111111276679
    return t,1619.5-x*s,1619.5+y*s,cosc
if __name__=='__main__':
    np.savez(B+'tiles.npz',names=np.array(names),cen=cen)
    t,x,y,c=tile(ra,dec)
    marg=45 # pixels (3 arcmin) so that the 0-250 kpc ring is inside the frame
    fr=(c>0)&(x>marg)&(x<3239-marg)&(y>marg)&(y<3239-marg)
    k=np.where(ok&fr)[0]
    np.savez(B+'gal.npz',i=k,ra=ra[k],dec=dec[k],z=z[k],m=m[k],red=red[k],q=q[k],lam=lam[k],t=t[k],x=x[k],y=y[k],zs=zs[k])
    print('in mass/z',ok.sum(),'on tiles',len(k),'red',red[k].sum(),'blue',(~red[k]).sum())
    print('per quarter red',np.bincount(q[k][red[k]]),'blue',np.bincount(q[k][~red[k]]),'tiles used',len(np.unique(t[k])))

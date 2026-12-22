import sys; sys.path.insert(0,'.')
from lib import *; import time
if __name__=='__main__':
    t=time.time(); d=load(); i=np.where(d['s']&d['red'])[0]; print('red in range',len(i),flush=True)
    a,sc,_,ng=measure(d['ra'][i],d['dec'][i],d['z'][i]); print('galaxies measured',int((ng>0).sum()),'rejected',int((ng==0).sum()),round(time.time()-t,1),'s; min block scatter pct 0,1,50:',np.nanpercentile(sc,[0,1,50]),flush=True)
    np.savez(H+'gal.npz',i=i,y=a[:,0],good=ng>0,sc=sc[:,0])
    for k,seed in enumerate((101,202)):
        rr,dd=randoms(d['ra'][i],d['dec'][i],10,seed); b,s2,us,n2=measure(rr,dd,d['z'][i],nkeep=4)
        print('randoms set',k,'with 4 good:',int((n2==4).sum()),' <3:',int((n2<3).sum()),round(time.time()-t,1),'s',flush=True)
        j=np.arange(len(i))[:,None]; np.savez(H+f'ran{k}.npz',y=b,n=n2,ra=rr[j,np.maximum(us,0)],dec=dd[j,np.maximum(us,0)])

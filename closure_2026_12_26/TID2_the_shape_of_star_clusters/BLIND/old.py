"""the earlier blind library, put into the form of this one"""
import glob; from core import *
D=EXT.replace('tid2_blind','tid1_blind')
for i,fn in enumerate(sorted(glob.glob(D+'/lib1_*.npz'))):
    z=np.load(fn); x=z['x'][...,:3]; k=len(x); t=(np.arange(k)+1)*.75; g=[a for q in(3,5.25,9,13.5,18,23.25) for a in(int(q/.75)-1,int(q/.75))]; g=[a for a in g if a<k]; g=g[:len(g)//2*2]; n=x.shape[1]; mm=float(z['mm'])
    np.savez(EXT+'/oldn_%03d.npz'%i,par=np.array([[n,float(z['rh']),float(z['q']),float(z['sp']),3.25,0,n*mm,mm]]),x=x[g].reshape(-1,3),m=z['m'],n=np.array([n]),times=t[g])
print(i+1)

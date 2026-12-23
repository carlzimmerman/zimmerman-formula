"""DWP1 blind second program: orbits of every link in every model, cached in the scratch folder.
usage: dwpb_orbits.py N TAG [nit] [p]   (starting distances drawn with density r_i^p per ln r_i, weighted back to r_i^3)"""
import sys, time, numpy as np
from multiprocessing import Pool
from dwpb_pull import *
N=int(sys.argv[1]); TAG=sys.argv[2]; NIT=int(sys.argv[3]) if len(sys.argv)>3 else 12; PW=float(sys.argv[4]) if len(sys.argv)>4 else 0.
D=links(); L=lib(); JOBS=[(m,ft) for ft in('canonical','alt') for m in('L0','L1','B')]+[('H','any'),('N','any')]
def one(j):
    m,ft=JOBS[j]; fn='%s/orb_%s_%s_%s.npz'%(SCR,TAG,m,ft)
    if os.path.exists(fn): return j,0,0
    t=time.time(); O=np.zeros((33,N,6)); W=np.zeros((33,N)); ns=0
    for i in range(33):
        f=table(m,ft,D['b1'][i],D['b2'][i],D['L1'][i],D['L2'][i])
        g=np.exp(np.linspace(np.log(20),np.log(120),46)); o,_=run(L,g,np.zeros(46),f); top=g[min(45,np.argmax(np.where(o[:,1]>0,o[:,0],0)>1300))]
        k=np.arange(N)+0.5+7919*i+1000003*(PW!=0); u=(k*0.7548776662466927)%1; e=(k*0.5698402909980532)%1       # R2 even filling of (ln r_i, eta)
        ri=np.exp(u*np.log(top)) if PW==0 else (1+u*(top**PW-1))**(1/PW); O[i],n=run(L,ri,e,f,nit=NIT); W[i]=ri**(3-PW); ns+=n
    np.savez(fn,O=O.astype('f4'),W=W); return j,time.time()-t,ns/33/N
if __name__=='__main__':
    with Pool(4) as p:
        for j,t,s in p.imap_unordered(one,range(len(JOBS))): print(JOBS[j],'%.0f s, %.0f steps per orbit'%(t,s),flush=True)

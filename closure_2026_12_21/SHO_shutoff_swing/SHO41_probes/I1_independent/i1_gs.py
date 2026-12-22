"""I1: stars' pull from the raw z, g, r profiles for 20 galaxies, Bessel functions, against the cached gs. python3 -I i1_gs.py dir"""
import sys,os; H=sys.argv[1]; sys.path.insert(0,H); os.chdir(H)
import numpy as np,pickle
from i1_field import *
np.set_printoptions(precision=3,suppress=True,linewidth=170)
S=pickle.load(open('../cache/sample.pkl','rb')); X=np.linspace(.1,6,60); A=[]
def prof(n,b):
    a=np.genfromtxt(f'../raw/profiles/{n}_{b}.prof',delimiter=',',skip_header=2)[:,:3]; m=np.isfinite(a).all(1)&(a[:,2]<.5)&(a[:,1]<30); return a[m]
print('ratio own/cached at 0.3 0.5 1 1.5 2 3 4 5 6 lengths')
for g in S[7::38]:
    z,gg,rr=[prof(g['n'],b) for b in('z','g','r')]; rd=g['Rd']; r=(np.arange(900)+.5)*14*rd/900
    re=min(q[-1,0] for q in(z,gg,rr)); re=min(re,g['R'][-1]); f=lambda q:np.interp(r,q[:,0],q[:,1])
    mz=f(z); o=r>re; k=(z[:,0]>.6*re)&(z[:,0]<=re); sl=max(np.polyfit(z[k,0],z[k,1],1)[0],.3/rd); mz[o]=np.interp(re,z[:,0],z[:,1])+sl*(r[o]-re)
    c=f(gg)-f(rr); c[o]=np.interp(re,r,c); c=np.array([np.mean(c[np.abs(r-x)<max(1.,.1*x)]) for x in r])
    sg=10**(-.4*mz+c); kp=g['rd']/rd; rk=r*kp; w=np.gradient(rk); sg=sg*g['L']/(2*np.pi*(sg*rk*w).sum())
    b=np.load(f"../cache/fields/{g['n']}.npz"); q=hankel(rk,sg,X*g['rd'],.196*g['rd']**.633,rb=g['rd'])/b['gs']; q=q[[2,4,9,14,19,29,39,49,59]]; A.append(q); print(f"{g['n']:26s}",q)
A=np.array(A); print('median',np.median(A,0)); print('scatter',A.std(0)); B=A/A[:,[4]]; print('median shape (2 lengths = 1)',np.median(B,0),'scatter',B.std(0))

# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# is the lane's 0.577 one lucky draw, or do the two codes differ? Same draw as cir1_own_motion.py put through my own claim B code; then many other draws.
import os, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
sys.dont_write_bytecode=True
sys.path.insert(0,_L)
w=sys.argv[1]; ND=int(sys.argv[2]); B=[float(q) for q in sys.argv[3].split(',')]; sys.argv=['x']
import numpy as np, time, json
from scipy.spatial import cKDTree
from cir1_sky import box
t0=time.time()
V=box(w); L,H,asc=V[6:]; k=V[2]>10.; pos,vel,m,Mh,up,lost=(q[k] for q in V[:6])
first=np.zeros(len(m),bool); s=np.lexsort((-Mh,up)); first[s[np.r_[True,up[s][1:]!=up[s][:-1]]]]=True; sg=1082.9*(.6774*Mh/1e15)**.3361
keep=m>10.08; hosts=np.where((m>11)&(m<11.5))[0]; idx=np.where(keep)[0]
print(w,'read %.0fs'%(time.time()-t0),flush=True)
G=[]
for ax in range(3):
    oth=[q for q in range(3) if q!=ax]; XY=pos[:,oth]%L; T=cKDTree(XY[idx],boxsize=L); nb=T.query_ball_point(XY[hosts],1/asc)
    n=np.fromiter((len(a) for a in nb),int,len(nb)); h=np.repeat(np.arange(len(hosts)),n); j=idx[np.concatenate([np.array(a,int) for a in nb])]; g=j!=hosts[h]; h,j=h[g],j[g]
    o=np.lexsort((-m[j],h)); h,j=h[o],j[o]; d=(XY[j]-XY[hosts[h]]+L/2)%L-L/2; d*=1e3*asc; G.append((h,j,np.hypot(*d.T),np.arctan2(d[:,0],d[:,1]),pos[:,ax]*H+vel[:,ax]))
mh=m[hosts]
def one(ax,x,e,b,who=None):
    h,j,R,pa,base=G[ax]; f=first if who is None else who; S=base+b*sg*f*x+e; dv=(S[j]-S[hosts[h]]+L*H/2)%(L*H)-L*H/2; near=abs(dv)<1000
    bad=np.zeros(len(hosts),bool); bad[h[near&(((m[j]>mh[h])&(R<1000))|((m[j]>mh[h]-.4)&(R<500)))]]=True
    c=np.flatnonzero(near&~bad[h]&(R>100)&(R<1000)&(abs(dv)>35.4)); hc=h[c]; st=np.r_[True,hc[1:]!=hc[:-1]]; i1=np.flatnonzero(st[:-1]&(hc[1:]==hc[:-1])); a1,a2=c[i1],c[i1+1]
    an=180-np.degrees(abs((pa[a1]-pa[a2]+np.pi)%(2*np.pi)-np.pi)); s=dv[a1]*dv[a2]>0; q=an<90; r=(an>=60)&(an<120)
    return np.array([s[q].sum(),q.sum(),s[r].sum(),r.sum(),s[~q].sum(),(~q).sum()],float)
P=lambda A: A[...,::2]/A[...,1::2]
J={}
for b in B:
    A=np.array([one(ax,np.random.default_rng(900+ax).normal(size=len(m)),np.random.default_rng(100+ax).normal(0,12,len(m)),b) for ax in range(3)]); lane=P(A.sum(0))
    D=np.array([[one(ax,(r:=np.random.default_rng([7,ax,sd])).normal(size=len(m)),r.normal(0,12,len(m)),b) for ax in range(3)] for sd in range(ND)]); Q=P(D.sum(1))
    print("%-4s own %.2f | the lane's draw, my code: within 90 %.4f, 60-120 %.4f, beyond %.4f (views %s) | %d other draws: within 90 %.4f, spread %.4f, lowest %.4f, highest %.4f; 60-120 %.4f; beyond %.4f | draws at or above the lane's: %d"%(w,b,*lane,' '.join('%.3f'%v for v in P(A)[:,0]),ND,Q[:,0].mean(),Q[:,0].std(ddof=1),Q[:,0].min(),Q[:,0].max(),Q[:,1].mean(),Q[:,2].mean(),(Q[:,0]>=lane[0]).sum()),flush=True); J['%g'%b]=[lane.tolist(),Q.mean(0).tolist(),Q.std(0,ddof=1).tolist()]
json.dump(J,open(_X + 'cir1/reader_seed_%s.json'%w,'w')); print('%.0fs'%(time.time()-t0))

# written by an independent reader of the page (26 December 2026); the folder names were changed when it was copied here, and the list of motions can now be given as a third argument
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# TNG300 by its cores (the lane's sky_box) plus a galaxy's own motion of 0, 0.22, 0.3 of the halo's spread, averaged over draws; own claim B code
import os, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
sys.dont_write_bytecode=True
D=_L + '/'; sys.path.insert(0,D)
ND=int(sys.argv[1]); keys=sys.argv[2].split(','); BS=[float(q) for q in sys.argv[3].split(',')] if len(sys.argv)>3 else (0,.22,.3); sys.argv=['x','0']
import numpy as np, time
from scipy.spatial import cKDTree
g={"__name__":"x","__file__":D+"cir1_core_way.py"}; exec(open(D+"cir1_core_way.py").read().split("BB = {")[0],g)
t0=time.time()
def run(tag,pos,vel,m,Mh,up,L,H,asc,bs):
    k=m>10.08; pos,vel,m,Mh,up=(q[k] for q in (pos,vel,m,Mh,up)); f=np.zeros(len(m),bool); s=np.lexsort((-Mh,up)); f[s[np.r_[True,up[s][1:]!=up[s][:-1]]]]=True; sg=1082.9*(.6774*Mh/1e15)**.3361; hosts=np.where((m>11)&(m<11.5))[0]; mh=m[hosts]; res={}
    for ax in range(3):
        oth=[q for q in range(3) if q!=ax]; XY=pos[:,oth]%L; T=cKDTree(XY,boxsize=L); nb=T.query_ball_point(XY[hosts],1/asc); n=np.fromiter((len(a) for a in nb),int,len(nb)); h=np.repeat(np.arange(len(hosts)),n); j=np.concatenate([np.array(a,int) for a in nb]); q=j!=hosts[h]; h,j=h[q],j[q]
        o=np.lexsort((-m[j],h)); h,j=h[o],j[o]; d=(XY[j]-XY[hosts[h]]+L/2)%L-L/2; d*=1e3*asc; R=np.hypot(*d.T); pa=np.arctan2(d[:,0],d[:,1]); base=pos[:,ax]*H+vel[:,ax]
        for b in bs:
            for sd in range(ND):
                r=np.random.default_rng([21,ax,sd]); x=r.normal(size=len(m)); S=base+b*sg*f*x+r.normal(0,12,len(m)); dv=(S[j]-S[hosts[h]]+L*H/2)%(L*H)-L*H/2; near=abs(dv)<1000
                bad=np.zeros(len(hosts),bool); bad[h[near&((m[j]>mh[h])|((m[j]>mh[h]-.4)&(R<500)))]]=True
                c=np.flatnonzero(near&~bad[h]&(R>100)&(R<1000)&(abs(dv)>35.4)); hc=h[c]; st=np.r_[True,hc[1:]!=hc[:-1]]; i1=np.flatnonzero(st[:-1]&(hc[1:]==hc[:-1])); a1,a2=c[i1],c[i1+1]
                an=180-np.degrees(abs((pa[a1]-pa[a2]+np.pi)%(2*np.pi)-np.pi)); s=dv[a1]*dv[a2]>0; q=an<90; z=np.minimum(abs(dv[a1]),abs(dv[a2]))>=300; mem=(up[j[a1]]==up[hosts[h[a1]]])&(up[j[a2]]==up[hosts[h[a2]]])
                res.setdefault((b,sd),[]).append([s[q].sum(),q.sum(),s[q&~z].sum(),(q&~z).sum(),s[q&z].sum(),(q&z).sum(),s[~q].sum(),(~q).sum(),(mem&q&z).sum(),(mem&q&~z).sum(),(s&mem&q&z).sum()])
    for b in bs:
        A=np.array([np.sum(res[(b,sd)],0) for sd in range(ND)],float); p=A[:,:8:2]/A[:,1:8:2]; m_=p.mean(0); er=(.0122,.0263)
        chi=((.5557-m_[1])/np.hypot(.0112,.008))**2+((.7727-m_[2])/np.hypot(.024,.020))**2
        print('%-22s own %.2f: all %.4f (draws %.4f) | slow %.4f | fast %.4f (part %.3f) | beyond 90 %.4f | both true members of the halo: fast pairs %.2f, slow pairs %.2f; fast same-way share among members %.3f | chi2 slow+fast against the real sky %.1f'%(tag,b,m_[0],p[:,0].std(ddof=1) if ND>1 else 0,m_[1],m_[2],(A[:,5]/A[:,1]).mean(),m_[3],(A[:,8]/A[:,5]).mean(),(A[:,9]/A[:,3]).mean(),(A[:,10]/A[:,8]).mean(),chi),flush=True)
for k in keys:
    if k=='um':
        pos,vel,m,Mh,up,_,L,H,asc=g['box']('um'); run('UniverseMachine',pos,vel,m,Mh,up,L,H,asc,BS)
    else:
        pos,listed,core,m,Mh,up,L,H,asc,*_=g['sky_box'](k); run('TNG300 '+k+' cores',pos,core,m,Mh,up,L,H,asc,BS)
print('%.0fs'%(time.time()-t0))

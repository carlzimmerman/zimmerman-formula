"""sources, usable sky, pairs, light galaxies, random points (positions only, no shear is read)"""
from common import *
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.ndimage import uniform_filter, uniform_filter1d
rng=np.random.default_rng(20261222)
def xyz(ra,de):
    a,d=np.radians(ra),np.radians(de); return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
chord=lambda deg:2*np.sin(np.radians(deg)/2)
def catalogue():
    d=fits.open(DESI)[1].data; f=d['Z_ASSIGNED_FLAG']
    c={k:np.array(d[v],float) for k,v in dict(ra='RA',de='DEC',z='Z',m='LOGMSTAR',r='APP_MAG_R').items()}
    c['q']=np.array(d['QUIESCENT'],bool); c['ok']=(f==0)|(f==-1); return c
def kids(ra,de,s=np.load(X+'fsk1/sky.npz')):
    U=s['FRESH']|s['OLD']; i=np.floor((ra-120)*10).astype(int); j=np.floor((de+7)*10).astype(int)
    g=(i>=0)&(j>=0)&(i<U.shape[0])&(j<U.shape[1]); o=np.zeros(len(ra),bool); o[g]=U[i[g],j[g]]; return o
def pairs(c,zl,zh,place):
    """MGP1's lone pairs; place(ra,de) = members allowed there"""
    A=np.flatnonzero(c['ok']&(c['z']>zl-.01)&(c['z']<zh+.01)&(c['m']>10.1)); P=xyz(c['ra'],c['de']); tA=cKDTree(P[A])
    M=np.flatnonzero(c['ok']&(c['z']>zl-.005)&(c['z']<zh+.005)&(c['m']>=10.6)&(c['m']<=11.4)); M=M[place(c['ra'][M],c['de'][M])]
    i,j=cKDTree(P[M]).query_pairs(chord(500/kpd(zl)),output_type='ndarray').T; i,j=M[i],M[j]
    zb=(c['z'][i]+c['z'][j])/2; dv=CKMS*(c['z'][i]-c['z'][j])/(1+zb); sep=lambda a,b:np.degrees(2*np.arcsin(np.linalg.norm(P[a]-P[b],axis=-1)/2))
    r=sep(i,j)*kpd(zb); k=(zb>zl)&(zb<zh)&(abs(dv)<1000)&(r>50)&(r<500)&(abs(c['m'][i]-c['m'][j])<=.5); i,j,zb,r=i[k],j[k],zb[k],r[k]
    un=np.flatnonzero(~c['ok']); tU=cKDTree(P[un]); keep=np.ones(len(i),bool)
    for n in range(len(i)):
        lim=min(c['m'][i[n]],c['m'][j[n]])-.4; fr=max(c['r'][i[n]],c['r'][j[n]])
        for a in (i[n],j[n]):
            q=A[tA.query_ball_point(P[a],chord(1000/kpd(zb[n])))]; q=q[(q!=i[n])&(q!=j[n])]
            if ((c['m'][q]>lim)&(abs(c['z'][q]-c['z'][a])*CKMS/(1+zb[n])<1500)).any(): keep[n]=False;break
            u=un[tU.query_ball_point(P[a],chord(300/kpd(zb[n])))]
            if (c['r'][u]<=fr).any(): keep[n]=False;break
    return np.c_[i,j][keep],zb[keep],r[keep]
def octants(c,ids):
    t=cKDTree(xyz(c['ra'],c['de'])); o=np.zeros(len(ids),bool)
    for n,a in enumerate(ids):
        q=np.array(t.query_ball_point(xyz(c['ra'][a:a+1],c['de'][a:a+1])[0],chord(.25))); q=q[q!=a]
        f=np.arctan2(c['de'][q]-c['de'][a],(c['ra'][q]-c['ra'][a])*np.cos(np.radians(c['de'][a]))); o[n]=len(set(np.floor(f/(np.pi/4)).astype(int)%8))==8
    return o
class Map:
    def __init__(s,ra,de):
        s.c=.02; s.d0=-20.; s.ny=int(60/s.c); s.nx=int(360/s.c); H=np.bincount(((de-s.d0)/s.c).astype(int)*s.nx+(ra/s.c).astype(int),minlength=s.nx*s.ny).reshape(s.ny,s.nx).astype(np.float32)
        cd=np.cos(np.radians(s.d0+(np.arange(s.ny)+.5)*s.c)); D=H/cd[:,None]; S=uniform_filter(D,3); b=50
        B=D.reshape(s.ny//b,b,s.nx//b,b).swapaxes(1,2).reshape(s.ny//b,s.nx//b,-1); B=np.where(B>0,B,np.nan)
        with np.errstate(all='ignore'):
            import warnings; warnings.simplefilter('ignore'); med=np.nanmedian(B,axis=2)
        ref=np.nanmedian(med); med=np.where(np.isfinite(med),np.maximum(med,.6*ref),ref); s.good=S>.3*np.repeat(np.repeat(med,b,0),b,1)
        F=uniform_filter1d(s.good.astype(np.float32),9,axis=0)
        for y in range(s.ny): F[y]=uniform_filter1d(F[y],2*int(round(4/cd[y]))+1)
        s.use=s.good&(F>=.7); s.area=(s.use*cd[:,None]).sum()*s.c**2; s.agood=(s.good*cd[:,None]).sum()*s.c**2; s.dens=len(ra)/s.agood/3600
    def ok(s,ra,de): return s.use[np.clip(((de-s.d0)/s.c).astype(int),0,s.ny-1),np.clip((ra/s.c).astype(int),0,s.nx-1)]
def randoms(M,ra,de,n):
    """n points per place, near it, on usable sky outside KiDS"""
    own=np.repeat(np.arange(len(ra)),n); a=np.full(len(own),np.nan); d=a.copy(); t=np.arange(len(own))
    for it in range(4000):
        if not len(t): break
        o=own[t]; dd=rng.uniform(-1.5,1.5,len(t)); y=de[o]+dd; dx=rng.uniform(-3,3,len(t)); x=ra[o]+dx/np.cos(np.radians(y))
        k=(dx**2+dd**2>.09)&(x>0)&(x<360); k[k]=M.ok(x[k],y[k])&~kids(x[k],y[k]); a[t[k]]=x[k]; d[t[k]]=y[k]; t=t[~k]
    assert not len(t); return own,a,d
def main():
    raw=np.concatenate([np.load(X+'sup2/raw/'+b,allow_pickle=False) for b in open(WG+'blocks.txt').read().split()]); n0=len(raw)
    key=(raw[:,0].astype(np.int64)<<32)+(raw[:,1].astype(np.int64)+2**31); u=np.unique(key,return_index=True)[1]
    print('sources',n0,'same place twice',n0-len(u)); raw=raw[u]
    ra,de=raw[:,0]/1e5,raw[:,1]/1e5; b=raw[:,5]-1; cap=np.where((ra>=95)&(ra<285),0,1); f=RESP[cap,b]*(1+MB[b])
    zt=np.zeros(len(ra)); r2=np.random.default_rng(5)
    for k,(z,n) in enumerate(nz()): m=b==k; zt[m]=np.interp(r2.random(m.sum()),np.cumsum(n)-n/2,z)
    np.savez(O+'src.npz',ra=ra,de=de,e1=(raw[:,2]/1e4/f).astype('f4'),e2=(raw[:,3]/1e4/f).astype('f4'),w=(raw[:,4]/100*f**2).astype('f4'),b=b.astype('u1'),dcs=Dc(np.clip(zt,0,4)).astype('f4'))
    M=Map(ra,de); print('good sky %.0f, usable %.0f sq deg, %.2f sources per sq arcmin'%(M.agood,M.area,M.dens)); c=catalogue()
    place=lambda a,d:M.ok(a,d)&~kids(a,d); I=[];Z=[];S=[];G=[]
    for g,(zl,zh) in enumerate(GZ):
        ij,zb,r=pairs(c,zl,zh,place); o=octants(c,ij.ravel()).reshape(-1,2).all(1); print(GN[g],'pairs before / after eight directions',len(o),o.sum())
        I.append(ij[o]);Z.append(zb[o]);S.append(r[o]);G.append(np.full(o.sum(),g))
    I=np.concatenate(I);G=np.concatenate(G);Z=np.concatenate(Z);S=np.concatenate(S); mem=I.ravel(); zm=np.repeat(Z,2)
    own,rr,rd=randoms(M,c['ra'][mem],c['de'][mem],20); _,mr,md=randoms(M,c['ra'][mem],c['de'][mem],1)
    # light galaxies of the same brightness
    P=xyz(c['ra'],c['de']); L=np.flatnonzero(c['ok']&(c['m']>8.5)&(c['m']<10.2)&(c['z']>.012)); L=L[place(c['ra'][L],c['de'][L])]
    H=np.flatnonzero(c['ok']&(c['m']>10.6)); tH=cKDTree(P[H]); want=(c['r'][L]>c['r'][mem].min()-.2)&(c['r'][L]<c['r'][mem].max()+.2); L=L[want]; al=np.ones(len(L),bool)
    for n,a in enumerate(L):
        q=H[tH.query_ball_point(P[a],chord(1000/kpd(c['z'][a])))]; al[n]=not (abs(c['z'][q]-c['z'][a])*CKMS/(1+c['z'][a])<1500).any()
    L=L[al]; L=L[np.argsort(c['r'][L])]; rl=c['r'][L]; lo=np.searchsorted(rl,c['r'][mem]-.15); hi=np.searchsorted(rl,c['r'][mem]+.15)
    print('light galaxies',len(L),'fewest matches for a member',(hi-lo).min(),'members with none',(hi==lo).sum())
    hi=np.maximum(hi,lo+1); hi=np.minimum(hi,len(L)); lo=np.minimum(lo,hi-1); li=L[(lo[:,None]+rng.random((len(mem),5))*(hi-lo)[:,None]).astype(int)].ravel(); lown=np.repeat(np.arange(len(mem)),5)
    o2,lr,ld=randoms(M,c['ra'][li],c['de'][li],4)
    big=np.flatnonzero(c['ok']&(c['m']>11.2)&(c['z']>.1)&(c['z']<.3)); big=big[place(c['ra'][big],c['de'][big])]; big=np.setdiff1d(big,mem)
    np.savez(O+'pts.npz',I=I,G=G,Z=Z,S=S,ra=c['ra'][I],de=c['de'][I],m=c['m'][I],q=c['q'][I],r=c['r'][I],zm=zm,ro=own,rr=rr,rd=rd,mr=mr,md=md,
        lo=lown,la=c['ra'][li],ldc=c['de'][li],lz=c['z'][li],lro=lown[o2],lr=lr,ld=ld,bra=c['ra'][big],bde=c['de'][big],bz=c['z'][big])
    print('pairs',len(G),np.bincount(G),'median light redshift %.3f'%np.median(c['z'][li]))
if __name__=='__main__': main()

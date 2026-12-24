from c1 import *
def ridge(S,D,ref=None):
    MG=[S['phot_g_mean_mag'+x]-5*np.log10(D['d']/10) for x in'12']; C=[S['bp_rp'+x].astype(float) for x in'12']
    if ref is None:
        X=np.r_[C[0],C[1]];Y=np.r_[MG[0],MG[1]]; ok=np.isfinite(X); e=np.quantile(X[ok],np.linspace(0,1,41)); ref=(.5*(e[1:]+e[:-1]),np.array([np.median(Y[ok&(X>=a)&(X<c)]) for a,c in zip(e[:-1],e[1:])]))
    return MG,C,[np.where(np.isfinite(x),y-np.interp(np.nan_to_num(x),*ref),0.) for x,y in zip(C,MG)],ref
def feat(S,D,ref,color):
    MG,C,dM,ref=ridge(S,D,ref); a=[np.clip(m,.6,11.1)-6 for m in MG]
    X=[np.ones(len(a[0])),a[0],a[1],a[0]**2,a[1]**2]
    if color: X+= [np.clip(dM[0],-1,1),np.clip(dM[1],-1,1)]
    return np.stack(X,1),ref,dM
def lad(X,y,it=60):
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    for _ in range(it):
        w=1/np.maximum(abs(y-X@b),.02); b=np.linalg.solve((X*w[:,None]).T@X,(X*w[:,None]).T@y)
    return b
if __name__=="__main__":
  rng=np.random.default_rng(0)
  for s in("near","far"):
    S=close(s); D=derive(S); D=derive(S,dm=D['dm']-T.geom(S,D)[0]); M=D['M1']+D['M2']; g,v=gv(D['sep'],D['v'],M); m=(D['sep']>.3)&(D['sep']<2)&(v<2)&(v>0)&(D['sep']>0)
    W=load(s); E=derive(W); E=derive(W,dm=E['dm']-T.geom(W,E)[0]); Mw=E['M1']+E['M2']; b0=fitD(E); show(s+" base geom",b0)
    q=np.quantile(M[m],np.linspace(0,1,8)); print("  close vt medians by Mtot",[(round(float(a),2),round(float(np.median(v[m&(M>=a)&(M<c)])),3)) for a,c in zip(q[:-1],q[1:])],"n",m.sum(),"err~",round(1.25*.35/np.sqrt(m.sum()/7),3))
    _,vw=gv(E['sep'],E['v'],Mw); mm=E['sep']<5; q=np.quantile(Mw,np.linspace(0,1,6)); print("  wide(2-5kAU) by Mtot",[(round(float(a),2),round(float(np.median(vw[mm&(Mw>=a)&(Mw<c)])),3)) for a,c in zip(q[:-1],q[1:])])
    for color in(0,1):
        X,ref,dM=feat(S,D,None,color); b=lad(X[m],v[m]); Xw,_,_=feat(W,E,ref,color); 
        def shift(b):
            f=np.clip(Xw@b/np.median(X[m]@b),.7,1.4); return fit(*gv(E['sep'],E['v']/f,Mw),nb=4),f   # vt/f, keep y (mass change in y small)
        r,f=shift(b); g2,_=gv(E['sep'],E['v'],Mw*f**2); r2=fit(g2,vw/f,nb=4)
        show("  scale from close pairs, color=%d"%color,r,b0); show("     also in y",r2,b0)
        bs=[]
        idx=np.flatnonzero(m)
        for t in range(16):
            i=rng.choice(idx,len(idx)); bb=lad(X[i],v[i],25); x=shift(bb)[0]; bs.append([x[z][0]-b0[z][0] for z in F])
        print("     coef",np.round(b,3),"boot sd of shift",np.std(bs,0).round(3),"mean",np.mean(bs,0).round(3), "f range",np.quantile(f,[.05,.5,.95]).round(3)); ly=np.log10(gv(E['sep'],E['v'],Mw)[0]/9.36e-11)
        print("     median f per bin",[round(float(np.median(f[(ly>=a)&(ly<c)])),3) for a,c in zip(wbp.EDGES[1:-1],wbp.EDGES[2:])])

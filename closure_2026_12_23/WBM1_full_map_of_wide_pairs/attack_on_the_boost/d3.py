# pm systematics by brightness (spin), empirical error inflation, close-pair anchor, ye and shape
from lib import *
import t1geom as T
from c1 import close
for s in("near","far"):
    S=load(s); D=derive(S); ct=T.geom(S,D)[0]; D=derive(S,dm=D['dm']-ct); M=D['M1']+D['M2']; b=fitD(D)
    z=(S['parallax1']-S['parallax_offset1']-S['parallax2']+S['parallax_offset2'])/np.hypot(S['parallax_error1'],S['parallax_error2']); G1,G2=S['phot_g_mean_mag1'],S['phot_g_mean_mag2']
    print(s,"parallax-difference width 1.4826MAD by G1:",[(lo,round(float(1.4826*np.median(abs(z[(G1>=lo)&(G1<hi)]-np.median(z)))),2)) for lo,hi in((5,11),(11,13),(13,15),(15,17))])
    # spin fit
    def des(S):
        r,e,n=T.frame(S['ra1'],S['dec1']); return np.concatenate([np.cross(np.eye(3)[None,:,:],r[:,None,:],axis=2)@e[:,:,None],np.cross(np.eye(3)[None,:,:],r[:,None,:],axis=2)@n[:,:,None]],0)[:,:,0]
    C=close(s); DC=derive(C); DC=derive(C,dm=DC['dm']-T.geom(C,DC)[0])
    SS=[(S,D),(C,DC)]
    for nm,f in(("G1<11,G2>13",lambda a,b:(a<11)&(b>13)),("G1 11-13,G2>13",lambda a,b:(a>=11)&(a<13)&(b>13)),("both>13",lambda a,b:(a>=13))):
        X=[];Y=[];
        for Q,E in SS:
            m=f(Q['phot_g_mean_mag1'],Q['phot_g_mean_mag2'])&(np.hypot(*E['dm'].T)<3)&(np.hypot(*E['dm'].T)>0); x=des({k:v[m] for k,v in Q.items()}); X.append(x); Y.append(np.r_[E['dm'][m][:,0],E['dm'][m][:,1]])
        X=np.concatenate(X);Y=np.concatenate(Y); w=np.ones(len(Y)); 
        for _ in range(20): B=np.linalg.solve((X*w[:,None]).T@X,(X*w[:,None]).T@Y); w=1/np.maximum(abs(Y-X@B),.02)
        rr=np.random.default_rng(0);  bs=[]
        for t in range(20):
            i=rr.integers(0,len(Y),len(Y)); x,y,ww=X[i],Y[i],w[i]; bs.append(np.linalg.solve((x*ww[:,None]).T@x,(x*ww[:,None]).T@y))
        print("   spin",nm,len(Y)//2,"mas/yr",B.round(3),"+-",np.std(bs,0).round(3))
        if nm!="both>13":
            m=f(G1,G2); dm=D['dm'].copy(); xx=des(S); n=len(G1); cor=np.stack([xx[:n]@B,xx[n:]@B],1); dm[m]-=cor[m]; show("     removed",fitD(derive(S,dm=dm)),b)
    # close-pair anchor
    g,v=gv(D['sep'],D['v'],M); gc,vc=gv(DC['sep'],DC['v'],DC['M1']+DC['M2']); mc=(DC['sep']>.5)&(DC['sep']<2)
    ly=np.log10(gc/9.36e-11)
    i1=np.argmin(abs(wbp.GRID-1)); mm=H.models()['canonical'][0][i1]
    print("  close-pair k (0.5-2 kAU) %.4f+-%.4f; close-pair k top bin only"%(np.median(vc[mc&(vc<6)])/mm[-1],1.25*np.std(vc[mc&(vc<2)])/mc.sum()**.5/mm[-1]))
    for k0 in(np.median(vc[mc&(vc<6)])/mm[-1],):
        for f in F:
            med,sig,_=wbp.bin_medians(np.log10(g/H.FOOT[f]),v,200,np.random.default_rng(1)); mod,ms=H.models()[f]; ok=np.isfinite(med); c=(((med-k0*mod)**2/(sig**2+ms**2))[:,ok]).sum(1); print("   gamma with k fixed at close pairs",f,round(wbp.GRID[c.argmin()],4),"base",b[f][0].round(4),"chi2",c.min().round(2))
    # shape and ye
    rng=np.random.default_rng(4); pop=wbp.make_population(900000,rng,dr4=True); gs=np.arange(.9,1.5001,.05)
    for nm,sc,pw in(("ye registered",1,1),("ye x0.5",.5,1),("ye x2",2,1),("ye x4",4,1),("steeper y^2",1,2)):
        out=[]
        for f in F:
            a0=H.FOOT[f]; ye=wbp.y_extN(a0)*sc; med,sig,_=wbp.bin_medians(np.log10(g/a0),v,200,np.random.default_rng(1)); X=[]
            for q in gs:
                gm=1+(q-1)*ye**pw/(ye**pw+(pop['g_true']/a0)**pw); vv=np.hypot(gm*pop['pmx']+pop['npmx'],gm*pop['pmy']+pop['npmy'])*4.74e3*pop['d_obs']/1000/pop['vc_obs']; X.append(wbp.bin_medians(np.log10(pop['g_proj']/a0),vv)[0])
            X=np.array(X); mg=np.stack([np.interp(wbp.GRID,gs,X[:,j]) for j in range(X.shape[1])],1); r_=wbp.fit_gamma(med,sig,(mg,H.models()[f][1]),wbp.GRID); out.append((f[:3],round(r_[0],4),round(r_[1],3),"chi2 %.1f"%r_[2]))
        print("  shape:",nm,out,flush=True)

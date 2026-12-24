from lib import *
import t1geom as T
# 1 validity of frame term
for s in("near","far"):
    S=load(s); D=derive(S); c0=T.geom(S,D,rv_on=False)[0]; ct=T.geom(S,D)[0]; k=4.74047*D['d']/1000
    M=D['M1']+D['M2']; vc=np.sqrt(H.G*M*H.MSUN/(D['sep']*H.KAU))/1e3
    # analytic: frame rotation = mu x dalpha sin(dec)
    da=np.radians((S['ra1']-S['ra2']+180)%360-180); an=np.stack([S['pmdec1'],-S['pmra1']],1)*(da*np.sin(np.radians(S['dec1'])))[:,None]
    print(s,"corr with analytic",[np.corrcoef(c0[:,i],an[:,i])[0,1] for i in(0,1)],"slope",[np.polyfit(c0[:,i],an[:,i],1)[0] for i in(0,1)])
    r=np.hypot(*c0.T)*k/vc
    for lo in(.05,.1,.2,.4):
        m=r>lo; a=np.hypot(*D['dm'].T)*k/vc; b=np.hypot(*(D['dm']-c0).T)*k/vc
        # regression of dm on c0: slope should be 1
        x=(c0*k[:,None]/vc[:,None])[m]; y=(D['dm']*k[:,None]/vc[:,None])[m]; good=(np.abs(y)<1.5).all(1); x,y=x[good],y[good]
        sl=(x*y).sum()/(x*x).sum(); er=np.sqrt((y-sl*x).var()/(x*x).sum())
        x2=((ct-c0)*k[:,None]/vc[:,None])
        print("  c0/vc >%.2f n=%d med vt before %.3f after %.3f  slope %.2f+-%.2f"%(lo,m.sum(),np.median(a[m]),np.median(b[m]),sl,er))
    x=x2; y=((D['dm']-c0)*k[:,None]/vc[:,None]); g=(np.abs(y)<1.5).all(1); sl=(x[g]*y[g]).sum()/(x[g]**2).sum(); print("  RV-term slope %.2f+-%.2f"%(sl,np.sqrt(y[g].var()/(x[g]**2).sum())))
    # bins medians
    for f in F:
        g_,v_=gv(D['sep'],D['v'],M); ly=np.log10(g_/H.FOOT[f]); med,sig,cnt=wbp.bin_medians(ly,v_,200,np.random.default_rng(1)); mm=H.models()[f][0]; i=np.argmin(abs(wbp.GRID-1)); j=np.argmin(abs(wbp.GRID-1.15))
        g2,v2=gv(D['sep'],np.hypot(*(D['dm']-ct).T)*k,M); med2,_,_=wbp.bin_medians(ly,v2)
        print("  ",f,"n",cnt); print("    data/Newton model",np.round(med/mm[i],3)); print("    err",np.round(sig/mm[i],3)); print("    after frame+RV  ",np.round(med2/mm[i],3)); print("    med M",[round(float(np.median(M[(ly>=a)&(ly<b)])),2) if ((ly>=a)&(ly<b)).any() else None for a,b in zip(wbp.EDGES[:-1],wbp.EDGES[1:])],"model1.15/1",np.round(mm[j]/mm[i],3))

"""Second program, step 6: after the reading. Checks thought of after the numbers were seen, except the first (G3 failed, so the rules ask for it)."""
import io,contextlib
src=open(__file__.replace("s2_after","s2_read_out")).read(); a,rest=src.split('say("== B: do the fast')
import sys; sys.argv=[sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(a)
C=SK["C"]
def Fz(lo,hi,K):
    c=lambda d:((d>lo)&(d<hi)).sum(-1).mean(); o,ch0,m=c(D),c(SK["none"]["d"]),c(K["d"]); den=m-ch0; F=(o-ch0)/den; e=np.hypot(np.sqrt(o+(ch0/3)**2)/den,.15); return int(o),round(float(ch0),1),round(float(m),1),round(float(F),3),round(float(e),3),"FEWER" if F+3*e<1 else "MORE" if F-3*e>1 else "AS MANY" if abs(F-1)<2*e else "CANNOT TELL"
say("required by G3: F for D from 1.5 x line (20.7) to 30: real, chance, made up, F, error, word")
for k in ("C","slow30","LO","HI"): say("  ",k,Fz(20.7,30,SK[k]),"   13.8 to 20:",Fz(13.8,20,SK[k]))
say("after: chance count under other views (13.8 to 20, 20 to 30): matched noise",np.round(ch[:2],1),"plain sign turns",np.round(ch_turn[:2],1)); say("   F with plain turns on the real side only %.2f"%((obs[:2].sum()-ch_turn[:2].sum())/(ladder1(C,30,.775)[:2].sum()-ch[:2].sum())),"; the same recipe on the 40 skies of the mix gives",round(float((H(C["d"])[:2].sum()-ch_turn[:2].sum())/(H(C["d"])[:2].sum()-ch[:2].sum())),2))
say("after: a cut that may bite from D = 20"); G_=[]
for L in (20,30,50,100,200):
    for c in np.linspace(0,1,41):
        d=ladder1(C,L,c)-ch
        for am in np.linspace(.1,2.5,97): x=np.maximum(ch+am*d,.05); G_.append(((obs*np.log(x)-x).sum(),L,c,am))
best=max(G_); mu=ch+best[3]*(ladder1(C,best[1],best[2])-ch); say("   best L %g c %.2f amplitude %.2f"%best[1:],"expected",np.round(mu,1),"real",obs)
q=fitcut(C,obs); say("   rules' cut: L %g c %.2f amplitude %.2f log likelihood behind by %.1f, expected"%(*q[1:],best[0]-q[0]),np.round(ch+q[3]*(ladder1(C,q[1],q[2])-ch),1))
sg=lambda kind,L,c:(lambda K,w:(((w*(K["sp"]>1.2)).sum(1).mean()-(SK["none"]["sp"]>1.2).sum(1).mean())/((w*(K["sp"]>1.2)*(K["d"]>LINE)).sum(1).mean()-(w*(K["sp"]<.8)*(K["d"]>LINE)).sum()/(w*(K["sp"]<.8)).sum()*(w*(K["sp"]>1.2)).sum(1).mean())))(SK[kind],np.where(SK[kind]["d"]>L,1-c,1.))
for L,c in ((best[1],best[2]),(20,.6),(20,.8),(30,.775)): p=sg("C",L,c); say("   H with cut L %g c %.2f: %.2f (fast made per bending fast pair %.2f)"%(L,c,.0987*266*p/(266-30.1),p))
say("after: is the likeness of the two stars' bends the turning of our line of sight (perspective)?")
z=np.load(os.path.join(ROOT,"_external_data/wbm11/stars.npz")); rv=np.stack([z["U|radial_velocity1"][pr],z["U|radial_velocity2"][pr]],1); r=np.nanmean(rv,1); n=len(G); RV=np.full(n,np.nan); RV[I]=r; RV[Jj]=r; pred=-2*np.stack([A["S_pmra"],A["S_pmdec"]],1)*(RV*A["S_parallax"]/4.74047/2.0626481e8)[:,None]; sb=np.sqrt(np.einsum("nii->ni",S["cb"])*S["k"][bins(G)][:,None]); ok=np.isfinite(RV)&(S["D"]<LINE); y=S["p7"][ok,5:7]/sb[ok]; x=pred[ok]/sb[ok]
say("   slope of bend on the foretold turning %.2f +- %.2f (stars %d); its size in errors, middle %.3f"%((x*y).sum()/(x*x).sum(),1/np.sqrt((x*x).sum()),ok.sum(),np.median(np.abs(x))))
Zs=lambda b:b/sb; quiet=(D<LINE)&np.isfinite(r); 
for lab,b in (("as measured",S["p7"][:,5:7]),("turning taken off",S["p7"][:,5:7]-np.nan_to_num(pred))): u=Zs(b); t=(u[I]*u[Jj]).sum(1)[quiet]/2; say("   mean product, %s: %.4f +- %.4f"%(lab,t.mean(),t.std()/np.sqrt(len(t))))
say("   middle error of a bend by brightness (mas/yr2)",[round(float(np.median(sb[bins(G)==i])),4) for i in range(10)])

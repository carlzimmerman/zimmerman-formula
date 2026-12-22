"""Attack (c), (a): the lane's estimator copy (read only) fed with (i) the ends of the C window, (ii) the exact two-body factor of twobody.py."""
import sys,os; sys.dont_write_bytecode=True
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..","NWT6_three_potentials"))
from nwt6_lib import *
from scipy.interpolate import RectBivariateSpline
T=np.load(os.path.join(H,"twobody.npz")); YY,PS=T["YY"],T["PS"]
g=Grid(nr=1000,nth=96,lmax=40); FT,x=sys.argv[1],float(sys.argv[2]); C0={"canonical":1.03,"alt":1.15}[FT]; est=Estimator(FT,x); lo,hi=BANDS[(FT,x)]
show=lambda t,v:print("  [%s] %s %-34s base %.4f six %.4f"%(FT,x,t,v[0],v[1:].mean()),flush=True)
print("[%s] %s band %.4f-%.4f"%(FT,x,lo,hi)); ftm=np.array([1.60,1.68,1.74,1.69,1.41])
for nm,law in (("formB",FORMB),("routeA",ROUTEA)):
    ye=law.ye(x*1e-10/A0[FT]); K=T["%s_%s_%s"%(FT,x,nm)]; kap=(K[:,:,0]-1)/(K[:,:,1]-1); o=np.argsort(np.cos(PS)); kap=kap[:,o]; cs=np.cos(PS)[o]
    ly=np.clip(-2*np.log(g.r),np.log(YY[0]),np.log(YY[-1])); kt=np.array([[0.]]); from scipy.interpolate import RegularGridInterpolator as RI
    U,LY=np.meshgrid(np.clip(g.u,cs[0],cs[-1]),ly,indexing="ij"); kt=RI((np.log(YY),cs),kap)(np.stack([LY,U],-1))
    for C in ((0.,C0) if nm=="routeA" else (0.,C0,C0*.95,C0*1.2)):
        s=solve(g,law,ye,Beta(C,5.,1.,2.,1) if C else None); B=s["Br"]; q=q2_si(g,s,FT)[0]/PARK
        show("%s C %.3f Q2 %+.2f total mass"%(nm,C,q),est.grade(g,B))
        if C in (0.,C0): show("%s C %.3f exact two-body"%(nm,C),est.grade(g,1+(B-1)*kt)); show("%s C %.3f record's f_tm"%(nm,C),est.grade(g,B,ftm))

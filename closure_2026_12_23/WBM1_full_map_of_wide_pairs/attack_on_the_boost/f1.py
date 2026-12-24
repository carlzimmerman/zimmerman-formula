from mock import *
from a1 import cos2
AB={"near":(1.75,.75),"far":None}
if __name__=="__main__":
    import re
    t=open(O+"/a2.out").read()
    for s in AB: 
        m=re.search(s+r" best alpha\(2k\)=([\d.]+) alpha\(30k\)=([\d.]+)",t); AB[s]=(float(m[1]),float(m[2]))
    init(); P=mp.get_context("fork").Pool(4)
    for s in("near","far"):
        z=ZZ[s]; 
        # robustness of the direction trend
        q=cos2(z,z.D['dm']-z.c0-z.cr); lx=np.log(z.D['sep']/6); vt=z.D['v']/z.vc; en=np.hypot(np.hypot(*z.sg[0].T),np.hypot(*z.sg[1].T))/2**.5*z.k/z.vc; G1=z.G[0]
        for nm,m in(("all, geometry removed",vt>0),("noise<0.05",en<.05),("vt>0.3",vt>.3),("vt<1",vt<1),("M<1.3",z.M<1.3),("M>1.3",z.M>1.3),("G1<13",G1<13),("G1>13",G1>13),("|b|>40",abs(z.S['b1'])>40),("|b|<40",abs(z.S['b1'])<40)):
            p,c=np.polyfit(lx[m],q[m],1,cov=True); print("  %s %-22s n=%d dA/dlns %.3f+-%.3f"%(s,nm,m.sum(),p[0],c[0,0]**.5))
        e=lin(*AB[s]); g=dict(frame=False,rv=False,vtcut=True); D=fitD(derive(z.S,dm=z.D['dm']-z.c0-z.cr)); show(s+" real, geometry removed",D)
        for nm,k in(("thermal",{}),("e(s) from directions",dict(elaw=e)),("e(s), hidden .25",dict(elaw=e,trip=.25)),("thermal + law",dict(boost=(1.1614,wbp.A0_CAN))),("e(s) + law",dict(elaw=e,boost=(1.1614,wbp.A0_CAN)))):
            x=run(P,s,{**g,**k},n=48); line("  sky "+nm,x); print("        sky-to-sky sd",x[:,:,0].std(0,ddof=1).round(3))
